#!/usr/bin/env python3
"""S2 driver: depth series, project caller, vcfeval benchmarks for every (damage level, arm, depth).

Usage: 11_s2_variants.py <map_dir> <out_dir> <threads> <levels: none,user,untreated> <builds: hs37d5,grch38> [depth labels: full,20x,10x,5x,2x]
 * depth calibration (per level, on the direct hs37d5 arm): subsample fractions that give the nominal mean CDS depth
   after MAPQ>=25 + duplicate removal; the same read-name-hash subsample (samtools view -s, seed 7) is then applied to
   every arm, so all arms of one depth contain the same reads.
 * calls: 08_call_single.py ; benchmarks: 09_bench_vcfeval.py against GIAB v4.2.1 (confident regions x CDS+-50bp) and
   CMRG v1.00 (x CDS+-50bp, and the full CMRG BED), for the project-QC and QUAL>=30 call sets.
"""
import sys, os, subprocess, json, time, threading
import numpy as np
from concurrent.futures import ThreadPoolExecutor
MAP, OUT, T, LEVELS, BUILDS = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4].split(","), sys.argv[5].split(",")
DEPTHS = sys.argv[6].split(",") if len(sys.argv) > 6 else ["full", "20x", "10x", "5x", "2x"]
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.dirname(HERE)
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", "."); P = f"{W}/packdir/pack"
REF = {"hs37d5": f"{R}/refs/hs37d5/hs37d5.fa", "grch38": f"{R}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"}
GB = {"hs37d5": "GRCh37", "grch38": "GRCh38"}
ARMS = {"hs37d5": [("direct_hs37d5", "{S}.hs37d5.bam"), ("chm13_to_hs37d5", "{S}.chm13_to_hs37d5-final.bam"), ("cn1_to_hs37d5", "{S}.cn1_to_hs37d5-final.bam")],
        "grch38": [("direct_grch38", "{S}.grch38.bam"), ("chm13_to_grch38", "{S}.chm13_to_grch38-final.bam"), ("cn1_to_grch38", "{S}.cn1_to_grch38-final.bam")]}
os.makedirs(OUT, exist_ok=True); os.makedirs(f"{OUT}/logs", exist_ok=True)

def gate(label):
    subprocess.run([f"{HERE}/memgate.sh", label], stdout=subprocess.DEVNULL)

def run(cmd, log):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    open(log, "a").write(f"$ {cmd}\n{r.stdout}{r.stderr}\n")
    if r.returncode: print("FAILED:", cmd[:200], flush=True)
    return r.returncode == 0

def depth_of(prefix):
    return float(dict(l.rstrip("\n").split("\t") for l in open(prefix + ".depth.tsv"))["mean_target_depth"])

# 1. calibration of subsample fractions on the direct hs37d5 arm (prep only)
frac = {}
for lvl in LEVELS:
    S = f"HG002anc_{lvl}"; bam = f"{MAP}/bams/{S}/{S}.hs37d5.bam"; cd = f"{OUT}/calib/{lvl}"; os.makedirs(cd, exist_ok=True)
    cal = f"{cd}/fractions.json"
    if not os.path.exists(cal):
        grid = [1.0, 0.5, 0.25, 0.12, 0.06, 0.03, 0.015]
        gate(f"s2_calibrate_{lvl}")
        def prep(f):
            o = f"{cd}/f{f}"
            if not os.path.exists(o + ".depth.tsv"):
                run(f"PREP_ONLY=1 python {HERE}/08_call_single.py {bam} {REF['hs37d5']} {P}/hs37d5/strata/cds.bed {o} 4 {f} 7", f"{OUT}/logs/calib_{lvl}.log")
            d = depth_of(o)
            for e in (".bam", ".bam.bai"):
                if os.path.exists(o + e): os.remove(o + e)
            return d
        with ThreadPoolExecutor(min(len(grid), max(1, T // 8))) as ex:
            ds = list(ex.map(prep, grid))
        res = {"grid": grid, "depth": ds, "fractions": {"full": 1.0}}
        lf, ld = np.log(grid[::-1]), np.log(ds[::-1])
        for lab in DEPTHS:
            if lab == "full": continue
            t = float(lab.rstrip("x"))
            if t < ds[0]:
                res["fractions"][lab] = float(np.exp(np.interp(np.log(t), ld, lf)))
        json.dump(res, open(cal, "w"), indent=1)
    frac[lvl] = json.load(open(cal))
    print(lvl, "calibration:", list(zip(frac[lvl]["grid"], [round(x, 2) for x in frac[lvl]["depth"]])), "->", frac[lvl]["fractions"], flush=True)

# 2. calls
jobs = []
for lvl in LEVELS:
    S = f"HG002anc_{lvl}"
    for b in BUILDS:
        for arm, pat in ARMS[b]:
            for lab in DEPTHS:
                if lab not in frac[lvl]["fractions"]: continue
                jobs.append((lvl, b, arm, lab, f"{MAP}/bams/{S}/" + pat.format(S=S), frac[lvl]["fractions"][lab]))
def call(j):
    lvl, b, arm, lab, bam, f = j
    o = f"{OUT}/calls/{lvl}/{arm}.{lab}"; os.makedirs(os.path.dirname(o), exist_ok=True)
    if not os.path.exists(o + ".callstats.tsv"):
        if not os.path.exists(bam): print("MISSING", bam, flush=True); return False
        gate(f"s2_call_{lvl}_{arm}_{lab}")
        ok = run(f"python {HERE}/08_call_single.py {bam} {REF[b]} {P}/{b}/strata/cds.bed {o} 8 {f} 7", f"{OUT}/logs/call_{lvl}_{arm}_{lab}.log")
        if ok and not os.environ.get("KEEP_BAM"):
            for e in (".bam", ".bam.bai"):
                if os.path.exists(o + e): os.remove(o + e)
        return ok
    return True
with ThreadPoolExecutor(max(1, T // 9)) as ex:
    okc = list(ex.map(call, jobs))
print("calls ok:", sum(okc), "/", len(jobs), flush=True)

# 3. benchmarks
for b in BUILDS:
    st = f"{OUT}/strata_cds_{b}.tsv"
    with open(st, "w") as f:
        for n in sorted(os.listdir(f"{P}/{b}/strata_cds")):
            if os.path.getsize(f"{P}/{b}/strata_cds/{n}"): f.write(f"{n[:-4]}\t{P}/{b}/strata_cds/{n}\n")
bj = []
for (lvl, b, arm, lab, bam, f), ok in zip(jobs, okc):
    if not ok: continue
    for cs in ("projectqc", "projectqc_nodepth", "qual30"):
        for ts, truth, reg in (("v4.2.1_x_cds50", f"{W}/bench/{b}.truth_v421.vcf.gz", f"{W}/bench/{b}.v421_x_cds50.bed"),
                               ("cmrg_x_cds50", f"{W}/dl/giab/HG002_{GB[b]}_CMRG_smallvar_v1.00.vcf.gz", f"{W}/bench/{b}.cmrg_x_cds50.bed"),
                               ("cmrg_all", f"{W}/dl/giab/HG002_{GB[b]}_CMRG_smallvar_v1.00.vcf.gz", f"{W}/bench/{b}.cmrg_all.bed")):
            bj.append((f"{OUT}/calls/{lvl}/{arm}.{lab}.{cs}.vcf.gz", truth, reg, f"{W}/ref_aux/{b}.sdf", f"{OUT}/strata_cds_{b}.tsv",
                       f"{OUT}/bench/{lvl}/{arm}.{lab}.{cs}.{ts}"))
def bench(j):
    c, truth, reg, sdf, st, o = j
    os.makedirs(os.path.dirname(o), exist_ok=True)
    if os.path.exists(o + ".counts.tsv"): return True
    return run(f"python {HERE}/09_bench_vcfeval.py {c} {truth} {reg} {sdf} {st} {o} 2", f"{OUT}/logs/bench.log")
gate("s2_bench")
with ThreadPoolExecutor(max(1, T // 3)) as ex:
    okb = list(ex.map(bench, bj))
print("benchmarks ok:", sum(okb), "/", len(bj), flush=True)
