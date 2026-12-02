#!/usr/bin/env python3
"""Post-hoc call set `projectqc_nodepth` for runs made before 08_call_single.py wrote it: every record of the QUAL>=30
VCF whose recorded project-QC failures (INFO/FAIL) are empty or only `depth_outlier`; then the same vcfeval benchmarks.
Identical by construction to what 08_call_single.py now writes (a project-QC pass requires QUAL>=30).
Usage: 15_posthoc_nodepth.py <s2_root> <level> <workers>"""
import sys, os, glob, gzip, subprocess
from concurrent.futures import ThreadPoolExecutor
ROOT, LVL, NW = sys.argv[1], sys.argv[2], int(sys.argv[3])
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.dirname(HERE)
GB = {"hs37d5": "GRCh37", "grch38": "GRCh38"}
jobs = []
for q in sorted(glob.glob(f"{ROOT}/{LVL}/vc/calls/{LVL}/*.qual30.vcf.gz")):
    o = q.replace(".qual30.vcf.gz", ".projectqc_nodepth.vcf")
    if not os.path.exists(o + ".gz"):
        n = 0
        with gzip.open(q, "rt") as f, open(o, "w") as g:
            for l in f:
                if l[0] == "#": g.write(l); continue
                info = l.split("\t", 8)[7]
                why = info[5:].split(",") if info.startswith("FAIL=") else []
                if not [w for w in why if w != "depth_outlier"]: g.write(l); n += 1
        subprocess.run(f"bgzip -f {o} && tabix -f -p vcf {o}.gz", shell=True, check=True)
        cs = q.replace(".qual30.vcf.gz", ".callstats.tsv")
        if "n_projectqc_nodepth" not in open(cs).read(): open(cs, "a").write(f"n_projectqc_nodepth\t{n}\n")
    base = os.path.basename(q)[:-len(".qual30.vcf.gz")]
    b = "grch38" if "grch38" in base else "hs37d5"
    for ts, truth, reg in (("v4.2.1_x_cds50", f"{W}/bench/{b}.truth_v421.vcf.gz", f"{W}/bench/{b}.v421_x_cds50.bed"),
                           ("cmrg_x_cds50", f"{W}/dl/giab/HG002_{GB[b]}_CMRG_smallvar_v1.00.vcf.gz", f"{W}/bench/{b}.cmrg_x_cds50.bed"),
                           ("cmrg_all", f"{W}/dl/giab/HG002_{GB[b]}_CMRG_smallvar_v1.00.vcf.gz", f"{W}/bench/{b}.cmrg_all.bed")):
        jobs.append((o + ".gz", truth, reg, f"{W}/ref_aux/{b}.sdf", f"{ROOT}/{LVL}/vc/strata_cds_{b}.tsv", f"{ROOT}/{LVL}/vc/bench/{LVL}/{base}.projectqc_nodepth.{ts}"))
def bench(j):
    c, truth, reg, sdf, st, o = j
    if os.path.exists(o + ".counts.tsv"): return True
    r = subprocess.run(f"python {HERE}/09_bench_vcfeval.py {c} {truth} {reg} {sdf} {st} {o} 2", shell=True, capture_output=True, text=True)
    return r.returncode == 0
with ThreadPoolExecutor(NW) as ex: ok = list(ex.map(bench, jobs))
print("posthoc nodepth benchmarks ok:", sum(ok), "/", len(jobs))
