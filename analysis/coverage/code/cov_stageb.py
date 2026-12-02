#!/usr/bin/env python
"""Stage b server for one coordinate build: loads the region resources once (combo arrays via O_DIRECT), forks <n> workers
and computes coverage for every library x arm of that build as soon as its deduplicated BAM exists.
Usage: cov_stageb.py <build> <n_workers>"""
import sys, os, time, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
from cov_lib import *
build = sys.argv[1]; NW = int(sys.argv[2])
def meminfo(k): return int([l for l in open('/proc/meminfo') if l.startswith(k + ':')][0].split()[1]) / 2**20
def arc(k): return int([l for l in open('/proc/spl/kstat/zfs/arcstats') if l.split()[0] == k][0].split()[2]) / 2**30
def mem(): return (f"MemFree={meminfo('MemFree'):.0f}GiB MemAvailable={meminfo('MemAvailable'):.0f}GiB ARC={arc('size'):.0f}GiB "
                   f"effective={meminfo('MemAvailable') + arc('size') - arc('c_min'):.0f}GiB")
log = open(f'{W}/logs/stageb_{build}.log', 'a')
def say(*a): print(time.strftime('%H:%M:%S'), *a, mem(), file=log, flush=True)
res = Res(build); res.load_combos(); say('resources loaded', build)
def work(t):
    t0 = time.time()
    try:
        n = coverage_one(res, *t); return t, n, round(time.time() - t0), None
    except Exception as e:
        import traceback; return t, -1, round(time.time() - t0), traceback.format_exc()[-600:]
tasks = [(l, a) for l in libraries() for a, v in ARMS.items() if v[1] == build]
done = lambda t: os.path.exists(f'{W}/scratch/per_bam/{t[0]}.{t[1]}.npz')
ready = lambda t: os.path.exists(f'{W}/scratch/dedup/{t[0]}.{t[1]}.dedup.bam.done')
submitted = set(); failed = []; running = []
with mp.get_context('fork').Pool(NW) as pool:
    while True:
        still = []
        for r in running:
            if not r.ready(): still.append(r); continue
            t, n, sec, err = r.get()
            say(t[0], t[1], 'b', 'reads', n, f'{sec}s', err or 'ok')
            if err: failed.append(t)
        running = still
        pend = [t for t in tasks if not done(t) and t not in submitted]
        if not pend and not running: break
        for t in pend:
            if len(running) >= NW: break
            if ready(t) and meminfo('MemAvailable') + arc('size') - arc('c_min') >= 120:
                submitted.add(t); running.append(pool.apply_async(work, (t,))); time.sleep(3)
        time.sleep(5)
say('END', build, 'failed', failed)
