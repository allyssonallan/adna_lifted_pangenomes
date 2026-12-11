#!/usr/bin/env python3
"""Full-scale levioSAM2 aDNA run: trim -> chunked bwa aln to 4 references -> merge -> levioSAM2 lifts.

Dependency-aware scheduler with a core budget; every task writes a .done marker so the run is resumable.
  references : hs37d5, grch38 (no-alt), chm13 (v2.0 maskedY + rCRS), cn1 (v1.0.1 maskedY + rCRS)
  lifts      : chm13->hs37d5, chm13->grch38, cn1->hs37d5, cn1->grch38 (self-built netted chains)
  mapping    : bwa aln -l $SEED -n 0.01 -o 2 ; samse ; 10M-read chunks so samse (single-threaded) parallelises
  trimming   : AdapterRemoval --trimns --trimqualities --minquality 20 --minlength 30 ; PE -> --collapse, keep
               collapsed + collapsed.truncated only (merged inserts = complete aDNA molecules)
Usage: run_full.py samples.tsv outdir [cores] [seed]
"""
import os, sys, time, subprocess, threading, csv, json, hashlib, shutil

SHEET, OUT = sys.argv[1], sys.argv[2]
CORES = int(sys.argv[3]) if len(sys.argv) > 3 else 176
SEED = sys.argv[4] if len(sys.argv) > 4 else "32"
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.abspath(OUT)
REFS = {"hs37d5": "refs/hs37d5/hs37d5.fa",
        "grch38": "refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna",
        "chm13": "refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa",
        "cn1": "refs/cn1/CN1v1.0.1_maskedY_rCRS.fa"}
REFS = {k: os.path.join(ROOT, v) for k, v in REFS.items()}
LIFTS = [("chm13", "hs37d5", "chains/chm13v2-hs37d5"), ("chm13", "grch38", "chains/chm13v2-grch38"),
         ("cn1", "hs37d5", "chains/cn1-hs37d5.selfbuilt"), ("cn1", "grch38", "chains/cn1-grch38.selfbuilt")]
CHUNK = int(os.environ.get("CHUNK", 10_000_000))
LOG = os.path.join(OUT, "progress.tsv")
lock = threading.Lock()


def sh(cmd, log):
    with open(log, "a") as lf:
        lf.write(f"\n$ {cmd}\n"); lf.flush()
        r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], stdout=lf, stderr=lf, cwd=ROOT)
    if r.returncode:
        raise RuntimeError(f"exit {r.returncode}: {cmd[:200]} (see {log})")


class Task:
    def __init__(self, name, threads, prio, fn, deps=()):
        self.name, self.threads, self.prio, self.fn, self.deps = name, threads, prio, fn, set(deps)
        self.done_flag = os.path.join(OUT, "done", name + ".done")


tasks, by_name = [], {}


def add(t):
    tasks.append(t); by_name[t.name] = t; return t


def trim_fn(s):
    def f():
        d = os.path.join(OUT, "trim"); os.makedirs(d, exist_ok=True)
        log = os.path.join(OUT, "logs", f"{s['sample']}.trim.log"); b = os.path.join(d, s["sample"])
        common = "--trimns --trimqualities --minquality 20 --minlength 30 --gzip --threads 8"
        if s["layout"] == "PE":
            sh(f"AdapterRemoval --file1 {s['fq1']} --file2 {s['fq2']} --basename {b} --collapse {common}", log)
            sh(f"cat {b}.collapsed.gz {b}.collapsed.truncated.gz > {b}.trim.fq.gz", log)
        else:
            parts = []
            for i, fq in enumerate(s["fq1"].split(",")):
                sh(f"AdapterRemoval --file1 {fq} --basename {b}.r{i} {common}", log); parts.append(f"{b}.r{i}.truncated.gz")
            sh(f"cat {' '.join(parts)} > {b}.trim.fq.gz", log)
        # split into 10M-read chunks
        cd = os.path.join(OUT, "chunks", s["sample"]); os.makedirs(cd, exist_ok=True)
        for name in os.listdir(cd):
            if name.startswith("c") and name.endswith(".fq.gz"):
                os.unlink(os.path.join(cd, name))
        sh(f"pigz -dc -p 4 {b}.trim.fq.gz | split -l {4 * CHUNK} -d -a 3 --additional-suffix=.fq "
           f"--filter='pigz -p 4 > $FILE.gz' - {cd}/c", log)
        sh(f"rm -f {b}.*truncated.gz {b}.*discarded.gz {b}.collapsed.gz {b}.singleton* {b}.pair*", log)
    return f


def map_chunk_fn(sample, ref, chunk):
    def f():
        d = os.path.join(OUT, "chunkbam", sample); os.makedirs(d, exist_ok=True)
        fq = os.path.join(OUT, "chunks", sample, chunk); p = os.path.join(d, f"{chunk}.{ref}")
        log = os.path.join(OUT, "logs", f"{sample}.{ref}.map.log")
        rg = f"@RG\\tID:{sample}\\tSM:{sample}\\tLB:{sample}\\tPL:ILLUMINA"
        sh(f"bwa aln -t 8 -l {SEED} -n 0.01 -o 2 {REFS[ref]} {fq} > {p}.sai 2>> {p}.aln.log && "
           f"bwa samse -r '{rg}' {REFS[ref]} {p}.sai {fq} 2>> {p}.aln.log | samtools sort -@ 2 -m 1500M -o {p}.bam - && rm -f {p}.sai", log)
    return f


def merge_fn(sample, ref):
    def f():
        d = os.path.join(OUT, "bams", sample); os.makedirs(d, exist_ok=True)
        cb = os.path.join(OUT, "chunkbam", sample); o = os.path.join(d, f"{sample}.{ref}.bam")
        log = os.path.join(OUT, "logs", f"{sample}.{ref}.map.log")
        sh(f"samtools merge -f -@ 16 -o {o} {cb}/c*.{ref}.bam && samtools index -@ 8 {o} && "
           f"samtools flagstat -@ 8 {o} > {o[:-4]}.flagstat && rm -f {cb}/c*.{ref}.bam", log)
    return f


def lift_fn(sample, src, tgt, chain):
    def f():
        d = os.path.join(OUT, "bams", sample)
        log = os.path.join(OUT, "logs", f"{sample}.{src}_to_{tgt}.lift.log")
        sh(f"SRC={src} SEED={SEED} scripts/04_leviosam2_adna.sh {sample} {d}/{sample}.{src}.bam {chain}.clft "
           f"{REFS[tgt]} {tgt} {chain}.commit_source.bed {chain}.defer_target.bed {d} 25 5 16", log)
    return f


def check_run_manifest(samples):
    """Reject stale or unprovenanced caches; use metadata for large input files."""
    paths = [SHEET, __file__, os.path.join(ROOT, "scripts/04_leviosam2_adna.sh")]
    for sample in samples:
        for field in ("fq1", "fq2"):
            paths.extend(p for p in sample[field].split(",") if p)
    for ref in REFS.values():
        paths.extend(ref + ext for ext in ("", ".amb", ".ann", ".bwt", ".pac", ".sa"))
    for _, _, chain in LIFTS:
        paths.extend(os.path.join(ROOT, chain + ext) for ext in
                     (".clft", ".commit_source.bed", ".defer_target.bed"))
    for tool in ("AdapterRemoval", "pigz", "bwa", "samtools", "leviosam2"):
        executable = shutil.which(tool)
        if not executable:
            raise RuntimeError(f"Missing required executable: {tool}")
        paths.append(executable)
    inputs = []
    for path in sorted(set(paths)):
        path = os.path.realpath(path)
        st = os.stat(path)
        inputs.append([path, st.st_size, st.st_mtime_ns])
    with open(SHEET, "rb") as sheet:
        digest = hashlib.sha256(sheet.read()).hexdigest()
    payload = {"seed": SEED, "chunk": CHUNK, "realign": os.environ.get("REALIGN", "0"),
               "inputs": inputs, "sheet_sha256": digest}
    manifest = os.path.join(OUT, "done", "run_manifest.json")
    if os.path.exists(manifest):
        with open(manifest) as fh:
            if json.load(fh) != payload:
                raise RuntimeError("Inputs/settings changed; use a fresh output directory.")
    else:
        if any(n.endswith(".done") for n in os.listdir(os.path.dirname(manifest))):
            raise RuntimeError("Legacy cache has no provenance; use a fresh output directory.")
        with open(manifest + ".tmp", "w") as fh:
            json.dump(payload, fh, sort_keys=True)
        os.replace(manifest + ".tmp", manifest)


def check_bam(path):
    if not os.path.isfile(path + ".bai"):
        raise RuntimeError(f"Missing BAM index: {path}; use a fresh output directory.")
    subprocess.run(["samtools", "quickcheck", path], check=True)


def build(samples):
    for s in samples:
        S = s["sample"]; w = int(s["gz_bytes"])
        add(Task(f"{S}.trim", 9, w * 10, trim_fn(s)))


def expand_after_trim(S, w):
    """Chunk list is only known once trimming finished."""
    chunks = sorted(c for c in os.listdir(os.path.join(OUT, "chunks", S)) if c.endswith(".fq.gz"))
    if not chunks or any(not os.path.getsize(os.path.join(OUT, "chunks", S, c)) for c in chunks):
        raise RuntimeError(f"No valid FASTQ chunks for {S}")
    new = []
    for ref in REFS:
        cn = []
        for c in chunks:
            n = f"{S}.{ref}.{c[:-6]}"
            if n not in by_name:
                cn.append(add(Task(n, 9, w, map_chunk_fn(S, ref, c), deps=[f"{S}.trim"])).name)
        new += cn
        if f"{S}.{ref}.merge" not in by_name:
            new.append(add(Task(f"{S}.{ref}.merge", 8, w, merge_fn(S, ref),
                                deps=[f"{S}.{ref}.{c[:-6]}" for c in chunks])).name)
    for src, tgt, chain in LIFTS:
        n = f"{S}.{src}_to_{tgt}.lift"
        if n not in by_name:
            new.append(add(Task(n, 17, w, lift_fn(S, src, tgt, chain), deps=[f"{S}.{src}.merge", f"{S}.{tgt}.merge"])).name)
    return new


def main():
    for d in ("logs", "done"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    with open(SHEET) as fh:
        samples = list(csv.DictReader(fh, delimiter="\t"))
    check_run_manifest(samples)
    weight = {s["sample"]: int(s["gz_bytes"]) for s in samples}
    build(samples)
    done, running, failed, free = set(), {}, {}, [CORES]
    for t in tasks:
        if os.path.exists(t.done_flag):
            done.add(t.name)
    for S in weight:
        if f"{S}.trim" in done:
            expand_after_trim(S, weight[S])
    for t in tasks:
        if os.path.exists(t.done_flag):
            done.add(t.name)
    for S in weight:
        if f"{S}.trim" in done:
            trimmed = os.path.join(OUT, "trim", S + ".trim.fq.gz")
            if not os.path.isfile(trimmed) or not os.path.getsize(trimmed):
                raise RuntimeError(f"Missing trimmed FASTQ: {trimmed}")
        for ref in REFS:
            if f"{S}.{ref}.merge" in done:
                check_bam(os.path.join(OUT, "bams", S, f"{S}.{ref}.bam"))
        for src, tgt, _ in LIFTS:
            if f"{S}.{src}_to_{tgt}.lift" in done:
                check_bam(os.path.join(OUT, "bams", S, f"{S}.{src}_to_{tgt}-final.bam"))
    cv = threading.Condition()

    def runner(t):
        t0 = time.time(); err = None
        try:
            t.fn()
            if t.name.endswith(".trim"):
                with cv:
                    S = t.name[:-5]; expand_after_trim(S, weight[S])
            with open(t.done_flag + ".tmp", "w") as fh:
                fh.write(f"{time.time() - t0:.0f}\n")
            os.replace(t.done_flag + ".tmp", t.done_flag)
        except Exception as e:
            err = str(e)
        with cv:
            free[0] += t.threads; running.pop(t.name, None)
            if err:
                failed[t.name] = err
            else:
                done.add(t.name)
            with open(LOG, "a") as lf:
                lf.write(f"{time.strftime('%F %T')}\t{t.name}\t{'FAIL ' + err if err else 'ok'}\t{time.time() - t0:.0f}s\t"
                         f"done={len(done)}/{len(tasks)}\n")
            cv.notify_all()

    with cv:
        while True:
            pend = [t for t in tasks if t.name not in done and t.name not in running and t.name not in failed]
            blocked = lambda t: any(d in failed for d in t.deps)
            ready = sorted([t for t in pend if t.deps <= done and not blocked(t)],
                           key=lambda t: (not t.name.endswith(".trim"), -t.prio))
            for t in ready:
                if t.threads <= free[0]:
                    free[0] -= t.threads; running[t.name] = t
                    threading.Thread(target=runner, args=(t,), daemon=True).start()
            if not running and not [t for t in ready if t.threads <= CORES]:
                break
            cv.wait(timeout=60)
    print(f"finished: {len(done)}/{len(tasks)} done, {len(failed)} failed")
    for k, v in failed.items():
        print("FAILED", k, v)
    for t in tasks:
        if t.name not in done and t.name not in failed:
            print("INCOMPLETE", t.name)
    return 1 if len(done) != len(tasks) else 0


if __name__ == "__main__":
    sys.exit(main())
