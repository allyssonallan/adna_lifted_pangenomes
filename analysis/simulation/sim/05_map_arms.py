#!/usr/bin/env python3
"""Map single-end FASTQs with the project settings to the four references and run the project's aDNA levioSAM2
wrapper (same commands as run_full.py: chunked `bwa aln -l 32 -n 0.01 -o 2` + samse + sort, merge, then
04_leviosam2_adna.sh with commit rules mapq:25 + hdist:5, deferred reads from the direct target BAM).

Usage: 05_map_arms.py <sheet.tsv: sample<TAB>fastq.gz> <outdir> <threads> [chunk_reads=2000000] [lifts=all|hs37d5]
Output: <outdir>/bams/<sample>/<sample>.{hs37d5,grch38,chm13,cn1}.bam and <sample>.{chm13,cn1}_to_{hs37d5,grch38}-final.bam
"""
import sys, os, subprocess, threading, time, glob
SHEET, OUT, CORES = sys.argv[1], os.path.abspath(sys.argv[2]), int(sys.argv[3])
CHUNK = int(sys.argv[4]) if len(sys.argv) > 4 else 2_000_000
LIFTSEL = sys.argv[5] if len(sys.argv) > 5 else "all"
HERE = os.path.dirname(os.path.abspath(__file__))
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
REFS = {"hs37d5": f"{R}/refs/hs37d5/hs37d5.fa",
        "grch38": f"{R}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna",
        "chm13": f"{R}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa",
        "cn1": f"{R}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa"}
LIFTS = [("chm13", "hs37d5", f"{R}/chains_full/chm13v2-hs37d5"), ("chm13", "grch38", f"{R}/chains_full/chm13v2-grch38"),
         ("cn1", "hs37d5", f"{R}/chains_full/cn1-hs37d5.selfbuilt"), ("cn1", "grch38", f"{R}/chains_full/cn1-grch38.selfbuilt")]
if LIFTSEL != "all":
    LIFTS = [l for l in LIFTS if l[1] in LIFTSEL.split(",")]
    REFS = {k: v for k, v in REFS.items() if k in ("chm13", "cn1") or k in LIFTSEL.split(",")}
SEED = "32"
os.makedirs(f"{OUT}/logs", exist_ok=True)
lock = threading.Lock()

def mem():
    mf = int([l for l in open("/proc/meminfo") if l.startswith("MemFree")][0].split()[1]) / 2**20
    ma = int([l for l in open("/proc/meminfo") if l.startswith("MemAvailable")][0].split()[1]) / 2**20
    st = {l.split()[0]: int(l.split()[2]) for l in open("/proc/spl/kstat/zfs/arcstats") if len(l.split()) == 3 and l.split()[2].isdigit()}
    arc = st["size"] / 2**30
    return mf, arc, ma + arc - st["c_min"] / 2**30

def sh(cmd, log):
    with open(log, "a") as lf:
        lf.write(f"\n$ {cmd}\n"); lf.flush()
        r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], stdout=lf, stderr=lf)
    if r.returncode:
        raise RuntimeError(f"exit {r.returncode}: {cmd[:300]} (see {log})")

class Task:
    def __init__(self, name, threads, cmd, log, deps=(), done=None):
        self.name, self.threads, self.cmd, self.log, self.deps, self.done = name, threads, cmd, log, set(deps), done

tasks = {}
def add(t): tasks[t.name] = t; return t.name

samples = [l.rstrip("\n").split("\t") for l in open(SHEET) if l.strip()]
for S, fq in samples:
    cd = f"{OUT}/chunks/{S}"; os.makedirs(cd, exist_ok=True); bd = f"{OUT}/bams/{S}"; os.makedirs(bd, exist_ok=True)
    cb = f"{OUT}/chunkbam/{S}"; os.makedirs(cb, exist_ok=True)
    if not os.path.exists(f"{cd}/.done"):
        subprocess.run(f"zcat {fq} | split -l {CHUNK*4} -d -a 3 --filter='bgzip -@2 > $FILE.fq.gz' - {cd}/c && touch {cd}/.done",
                       shell=True, check=True)
    chunks = sorted(os.path.basename(c) for c in glob.glob(f"{cd}/c*.fq.gz"))
    rg = f"@RG\\tID:{S}\\tSM:{S}\\tLB:{S}\\tPL:ILLUMINA"
    for ref in REFS:
        o = f"{bd}/{S}.{ref}.bam"; cn = []
        for c in chunks:
            p = f"{cb}/{c}.{ref}"
            cn.append(add(Task(f"{S}.{ref}.{c}", 9,
                f"bwa aln -t 8 -l {SEED} -n 0.01 -o 2 {REFS[ref]} {cd}/{c} > {p}.sai 2>> {p}.aln.log && "
                f"bwa samse -r '{rg}' {REFS[ref]} {p}.sai {cd}/{c} 2>> {p}.aln.log | samtools sort -@ 2 -m 1500M -o {p}.bam - && rm -f {p}.sai",
                f"{OUT}/logs/{S}.{ref}.map.log", done=o + ".bai")))
        add(Task(f"{S}.{ref}.merge", 8,
                 f"samtools merge -f -@ 8 -o {o} {cb}/c*.{ref}.bam && samtools index -@ 8 {o} && "
                 f"samtools flagstat -@ 8 {o} > {o[:-4]}.flagstat && rm -f {cb}/c*.{ref}.bam",
                 f"{OUT}/logs/{S}.{ref}.map.log", deps=cn, done=o + ".bai"))
    for src, tgt, chain in LIFTS:
        add(Task(f"{S}.{src}_to_{tgt}", 16,
                 f"SRC={src} SEED={SEED} {HERE}/04_leviosam2_adna.sh {S} {bd}/{S}.{src}.bam {chain}.clft {REFS[tgt]} {tgt} "
                 f"{chain}.commit_source.bed {chain}.defer_target.bed {bd} 25 5 16",
                 f"{OUT}/logs/{S}.{src}_to_{tgt}.lift.log", deps=[f"{S}.{src}.merge", f"{S}.{tgt}.merge"],
                 done=f"{bd}/{S}.{src}_to_{tgt}-final.bam.bai"))

done, failed, running = set(), set(), {}
for t in tasks.values():
    if t.done and os.path.exists(t.done): done.add(t.name)
free = [CORES]; lastlaunch = [0.0]
def run(t):
    t0 = time.time()
    try:
        sh(t.cmd, t.log); ok = True
    except Exception as e:
        ok = False; print("FAILED", t.name, e, flush=True)
    with lock:
        free[0] += t.threads; running.pop(t.name)
        (done if ok else failed).add(t.name)
        with open(f"{OUT}/logs/progress.tsv", "a") as f:
            f.write(f"{t.name}\t{'ok' if ok else 'FAIL'}\t{time.time()-t0:.0f}\n")
last = 0
while True:
    with lock:
        pend = [t for t in tasks.values() if t.name not in done and t.name not in failed and t.name not in running]
        if not pend and not running: break
        ready = [t for t in pend if t.deps <= done]
        blocked = [t for t in pend if t.deps & failed]
        for t in blocked: failed.add(t.name)
        mf, arc, eff = mem()
        if time.time() - last > 600:
            print(time.strftime("%H:%M:%S"), f"MemFree {mf:.0f} GiB ARC {arc:.0f} GiB effective {eff:.0f} GiB done {len(done)}/{len(tasks)} running {len(running)}", flush=True); last = time.time()
        # gate (user decision 1 Dec 2026): effective memory = MemAvailable + (ARC - c_min) >= 120 GiB;
        # ramp slowly: at most ONE new process per 20 s so the ARC can release memory
        if eff >= 120 and time.time() - lastlaunch[0] >= 20:
            for t in sorted(ready, key=lambda t: -t.threads):
                if t.threads <= free[0]:
                    free[0] -= t.threads; running[t.name] = t; lastlaunch[0] = time.time()
                    threading.Thread(target=run, args=(t,), daemon=True).start()
                    break
    time.sleep(3)
mf, arc, eff = mem()
print(time.strftime("%H:%M:%S"), f"finished: {len(done)} ok, {len(failed)} failed; MemFree {mf:.0f} GiB ARC {arc:.0f} GiB effective {eff:.0f} GiB", flush=True)
sys.exit(1 if failed else 0)
