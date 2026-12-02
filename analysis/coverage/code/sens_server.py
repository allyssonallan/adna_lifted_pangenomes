#!/usr/bin/env python
"""Server for the duplicate-rule sensitivity pass: loads the region resources of one coordinate build once (combination arrays via
O_DIRECT), forks <n> workers; each worker streams one source BAM (dd O_DIRECT) and computes coverage under the alternative rules.
Memory gate as approved by the user (MemAvailable + ARC size - ARC c_min >= 120 GiB); MemFree / ARC logged at every completion.
Usage: sens_server.py <build> <n_workers> [library ...]"""
import sys, os, time, random, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
from cov_lib import Res
from sens_lib import sens_one
build = sys.argv[1]; NW = int(sys.argv[2]); only = sys.argv[3:]
def meminfo(k): return int([l for l in open('/proc/meminfo') if l.startswith(k + ':')][0].split()[1]) / 2**20
def arc(k): return int([l for l in open('/proc/spl/kstat/zfs/arcstats') if l.split()[0] == k][0].split()[2]) / 2**30
def mem(): return (f"MemFree={meminfo('MemFree'):.1f}GiB MemAvailable={meminfo('MemAvailable'):.1f}GiB ARC={arc('size'):.1f}GiB "
                   f"effective={meminfo('MemAvailable') + arc('size') - arc('c_min'):.1f}GiB")
log = open(f'{W}/logs/sens_{build}.log', 'a')
def say(*a): print(time.strftime('%H:%M:%S'), *a, mem(), file=log, flush=True)
res = Res(build, read_beds=False); res.load_combos(); say('resources loaded', build)
def work(t):
    t0 = time.time()
    try:
        n = sens_one(res, *t); return t, n, round(time.time() - t0), None
    except Exception:
        import traceback; return t, -1, round(time.time() - t0), traceback.format_exc()[-700:]
tasks = [(l, a) for l in libraries() for a, v in ARMS.items() if v[1] == build and (not only or l in only)]
random.Random(7).shuffle(tasks)                     # mix large and small BAMs
tasks = [t for t in tasks if not os.path.exists(f'{W}/scratch/sens/{t[0]}.{t[1]}.npz')]
failed = []; running = []; i = 0
with mp.get_context('fork').Pool(NW) as pool:
    while i < len(tasks) or running:
        still = []
        for r in running:
            if not r.ready(): still.append(r); continue
            t, n, sec, err = r.get(); say(t[0], t[1], 'reads', n, f'{sec}s', err or 'ok')
            if err: failed.append(t)
        running = still
        while i < len(tasks) and len(running) < NW and meminfo('MemAvailable') + arc('size') - arc('c_min') >= 120:
            say('launch', *tasks[i]); running.append(pool.apply_async(work, (tasks[i],))); i += 1; time.sleep(3)
        time.sleep(5)
say('END', build, 'failed', failed)
