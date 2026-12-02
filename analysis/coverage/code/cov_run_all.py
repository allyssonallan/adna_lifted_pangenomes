#!/usr/bin/env python
"""Driver for stage a (filter + dedup; I/O-bound, 3 thread tokens per stream) for all libraries x arms
(stage b runs in the per-build servers, cov_stageb.py).
Memory gate (approved by the user on 1 Dec 2026 in place of the literal MemFree >= 120 GiB rule, because the ZFS ARC fills
RAM with reclaimable cache): launch only while  MemAvailable + (ARC size - ARC c_min) >= 120 GiB;
at most MAXA dedup streams and MAXB coverage workers; launches are staggered (>= 3 s apart).
MemFree, MemAvailable and ARC size are logged at every task completion.
Usage: cov_run_all.py <total_thread_tokens> <max_stage_a> <max_stage_b>"""
import sys, os, time, subprocess, threading
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
TOK, MAXA, MAXB = map(int, sys.argv[1:4])
cv = threading.Condition(); state = {'free': TOK, 'a': 0, 'b': 0, 'last': 0.0}
def meminfo(k):
    return int([l for l in open('/proc/meminfo') if l.startswith(k + ':')][0].split()[1]) / 2**20
def arc(k):
    return int([l for l in open('/proc/spl/kstat/zfs/arcstats') if l.split()[0] == k][0].split()[2]) / 2**30
def effective_gib():
    return meminfo('MemAvailable') + arc('size') - arc('c_min')
def acquire(n, st):
    cap = MAXA if st == 'a' else MAXB
    with cv:
        while state['free'] < n or state[st] >= cap or effective_gib() < 120 or time.time() - state['last'] < 3:
            cv.wait(timeout=3)
        state['free'] -= n; state[st] += 1; state['last'] = time.time()
def release(n, st):
    with cv:
        state['free'] += n; state[st] -= 1; cv.notify_all()
log = open(f'{W}/logs/run_all.log', 'a'); lock = threading.Lock()
def say(*a):
    with lock: print(time.strftime('%H:%M:%S'), *a, f"MemFree={meminfo('MemFree'):.0f}GiB MemAvailable={meminfo('MemAvailable'):.0f}GiB "
                     f"ARC={arc('size'):.0f}GiB effective={effective_gib():.0f}GiB", file=log, flush=True)
def run(lib, arm):
    build = ARMS[arm][1]
    dd = f'{W}/scratch/dedup/{lib}.{arm}.dedup.bam.done'; out = f'{W}/scratch/per_bam/{lib}.{arm}.npz'
    for stage, n, done in (('a', 3, dd),):
        if os.path.exists(done): continue
        acquire(n, stage); t = time.time()
        try:
            r = subprocess.run(['python', f'{W}/code/cov_one.py', lib, arm, '1'], capture_output=True, text=True,
                               env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1'))
        finally:
            release(n, stage)
        say(lib, arm, stage, 'rc', r.returncode, f'{time.time()-t:.0f}s', r.stderr.strip().split('\n')[-1][:300] if r.returncode else '')
        if r.returncode: return
sizes = {}
for lib in libraries():
    for arm, v in ARMS.items():
        sizes[(lib, arm)] = os.path.getsize(f'{R}/full/bams/{lib}/{lib}.{v[0]}')
tasks = sorted(sizes, key=lambda k: -sizes[k])
say('START', len(tasks), 'tasks; tokens', TOK, 'max a', MAXA, 'max b', MAXB)
ths = [threading.Thread(target=run, args=t) for t in tasks]
for t in ths: t.start()
for t in ths: t.join()
say('END')
