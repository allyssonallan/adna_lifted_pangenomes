#!/usr/bin/env python3
"""Benchmark one call set against a GIAB truth set with rtg vcfeval (annotate mode) and count per variant type,
chromosome and stratum.

Genotype-level (default vcfeval, comparable to hap.py): TP = BASE/CALL=TP; FN = BASE in {FN, FN_CA};
FP = CALL in {FP, FP_CA} (a zygosity error is both a FP and a FN). Allele-level: FN_CA / FP_CA count as TP.
Variant type: SNV if REF and every ALT have length 1, else INDEL.
Usage: 09_bench_vcfeval.py <calls.vcf.gz> <truth.vcf.gz> <eval_regions.bed> <sdf> <strata.tsv: name<TAB>bed> <out_prefix> [threads]
Writes <out_prefix>.counts.tsv : stratum, chrom, vtype, tp_base, fn, fn_ca, tp_call, fp, fp_ca
"""
import sys, os, subprocess, shutil, collections, gzip
CALLS, TRUTH, REG, SDF, STRATA, OUT = sys.argv[1:7]
T = sys.argv[7] if len(sys.argv) > 7 else "2"
d = OUT + ".vcfeval"
if os.path.exists(d): shutil.rmtree(d)
SB = __import__("os").path.join(__import__("os").environ.get("CONDA_ENVS_DIR", __import__("os").path.expanduser("~/miniforge3/envs")), "simbench", "bin")      # rtg-tools 3.13 (and its java) live in the simbench env
RTG = SB + "/rtg" if os.path.exists(SB + "/rtg") else "rtg"
env = dict(os.environ); env["PATH"] = SB + ":" + env["PATH"]
r = subprocess.run([RTG, "RTG_MEM=8G", "vcfeval", "-b", TRUTH, "-c", CALLS, "-t", SDF, "-e", REG, "-o", d, "--output-mode", "annotate",
                    "--threads", T, "--no-roc"], capture_output=True, text=True, env=env)
open(OUT + ".vcfeval.log", "w").write(r.stdout + r.stderr)
if r.returncode: sys.exit(f"vcfeval failed: {OUT}")
recs = []   # (chrom, pos0, vtype, side, status)
for side, fn, key in (("base", "baseline.vcf.gz", "BASE="), ("call", "calls.vcf.gz", "CALL=")):
    for l in gzip.open(f"{d}/{fn}", "rt"):
        if l[0] == "#": continue
        p = l.split("\t", 8)
        stt = [x[len(key):] for x in p[7].split(";") if x.startswith(key)]
        if not stt or stt[0] not in ("TP", "FN", "FN_CA", "FP", "FP_CA"): continue
        vt = "SNV" if len(p[3]) == 1 and all(len(a) == 1 for a in p[4].split(",")) else "INDEL"
        recs.append((p[0], int(p[1]) - 1, vt, side, stt[0]))
bed = OUT + ".var.bed"
with open(bed, "w") as f:
    for i, (c, s, vt, side, stt) in enumerate(recs): f.write(f"{c}\t{s}\t{s+1}\t{i}\n")
cnt = collections.Counter()
def add(name, idxs):
    for i in idxs:
        c, s, vt, side, stt = recs[i]; cnt[(name, c, vt, side, stt)] += 1
add("all", range(len(recs)))
for l in open(STRATA):
    nm, b = l.rstrip("\n").split("\t")
    o = subprocess.run(f"bedtools intersect -u -a {bed} -b {b} | cut -f4", shell=True, capture_output=True, text=True, check=True).stdout
    add(nm, [int(x) for x in o.split()])
os.remove(bed); shutil.rmtree(d)
keys = sorted({k[:3] for k in cnt})
with open(OUT + ".counts.tsv", "w") as f:
    f.write("stratum\tchrom\tvtype\ttp_base\tfn\tfn_ca\ttp_call\tfp\tfp_ca\n")
    for s, c, vt in keys:
        g = lambda side, stt: cnt.get((s, c, vt, side, stt), 0)
        f.write(f"{s}\t{c}\t{vt}\t{g('base','TP')}\t{g('base','FN')}\t{g('base','FN_CA')}\t{g('call','TP')}\t{g('call','FP')}\t{g('call','FP_CA')}\n")
