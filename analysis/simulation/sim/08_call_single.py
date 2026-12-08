#!/usr/bin/env python3
"""Single-sample variant calling with the project's caller and QC (logic of 12_call_variants.py) on any reference.

prep  : MAPQ>=25 primary reads [optional read-name-hash subsample, identical reads in every arm]
        -> samtools markdup -s -r (duplicates removed) -> bamUtil trimBam 3 --clip (3 bp soft-clip at both ends)
        -> sort, index; sex from chrY / autosome read density (M if >= 0.03); mosdepth mean depth over a target BED.
call  : bcftools mpileup -q 25 -Q 30 --max-depth 2000 -a AD,ADF,ADR,DP | bcftools call -m -v   (15 Mb chunks)
filter: biallelic records; per-genotype project QC: QUAL>=30, alt reads>=3, alt reads on both strands,
        alt fraction>=0.25, het allele-balance binomial p>=0.01, depth within 0.5-2x the sample median depth at
        records with DP>=3, no heterozygous chrX calls in males.
Outputs <out>.projectqc.vcf.gz (genotypes passing every filter), <out>.projectqc_nodepth.vcf.gz (every filter except
the depth-outlier rule, which rejects well-covered target sites of a deep exome because the median is taken over all
records with DP>=3, mostly off-target) and <out>.qual30.vcf.gz (QUAL>=30 only).
Usage: 08_call_single.py <src.bam> <ref.fa> <target.bed> <out_prefix> <threads> [subsample_fraction] [seed]
"""
import sys, os, subprocess, math, gzip
from concurrent.futures import ThreadPoolExecutor
SRC, REF, TBED, OUT, T = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
FRAC = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
SEEDN = int(sys.argv[7]) if len(sys.argv) > 7 else 7

def sh(cmd):
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout

def binom_two_sided(k, n, p=0.5):
    # Two-sided exact binomial test: total probability of the outcomes no more likely than k (as scipy.stats.binomtest).
    if n == 0:
        return 1.0
    try:
        pmf = [math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(n + 1)]
    except OverflowError:
        # From n = 1030 math.comb(n, i) no longer fits in a float: same test in log space (results below n = 1030
        # are unchanged, since that path is never taken there).
        lc = math.lgamma(n + 1)
        logpmf = [lc - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * math.log(p) + (n - i) * math.log1p(-p)
                  for i in range(n + 1)]
        cut = logpmf[k] + math.log1p(1e-9)
        return min(1.0, sum(math.exp(x) for x in logpmf if x <= cut))
    return min(1.0, sum(x for x in pmf if x <= pmf[k] * (1 + 1e-9)))

bam = OUT + ".bam"
if not os.path.exists(OUT + ".depth.tsv"):
    sub = f"-s {SEEDN}{('%.6f' % FRAC)[1:]}" if FRAC < 0.999999 else ""
    sh(f"samtools view -u -@4 -F 0x904 -q 25 {sub} {SRC} | samtools markdup -@4 -s -r - {OUT}.dedup.bam 2> {OUT}.markdup.txt")
    sh(f"bam trimBam {OUT}.dedup.bam {OUT}.clip.bam 3 --clip > {OUT}.trimbam.log 2>&1 && "
       f"samtools sort -@4 -o {bam} {OUT}.clip.bam && samtools index {bam} && rm {OUT}.dedup.bam {OUT}.clip.bam")
    st = [l.split() for l in sh(f"samtools idxstats {bam}").splitlines()]
    cnt = {l[0]: int(l[2]) for l in st}; ln = {l[0]: int(l[1]) for l in st}
    pre = "chr" if "chr1" in cnt else ""
    auto = sum(cnt[f"{pre}{i}"] for i in range(1, 23)); autol = sum(ln[f"{pre}{i}"] for i in range(1, 23))
    ry = (cnt[f"{pre}Y"] / ln[f"{pre}Y"]) / (auto / autol)
    sex = "M" if ry >= 0.03 else ("F" if ry <= 0.003 else "ambiguous")
    sh(f"mosdepth -t 4 -n -x -b {TBED} {OUT}.md {bam}")
    tot = [l.split("\t") for l in open(f"{OUT}.md.mosdepth.summary.txt")]
    reg = [l for l in tot if l[0] == "total_region"][0]
    nreads = sum(cnt.values())
    with open(OUT + ".depth.tsv", "w") as f:
        f.write(f"reads_after_dedup\t{nreads}\nmean_target_depth\t{reg[3]}\ny_ratio\t{ry:.4f}\nsex\t{sex}\nsubsample_fraction\t{FRAC}\n")
    for e in (".md.mosdepth.global.dist.txt", ".md.mosdepth.region.dist.txt", ".md.regions.bed.gz", ".md.regions.bed.gz.csi"):
        if os.path.exists(OUT + e): os.remove(OUT + e)
info = dict(l.rstrip("\n").split("\t") for l in open(OUT + ".depth.tsv"))
sex = info["sex"]
if os.environ.get("PREP_ONLY"):
    print(OUT, "depth", info["mean_target_depth"], flush=True); sys.exit(0)

raw = OUT + ".raw.vcf.gz"
if not os.path.exists(raw + ".tbi"):
    os.makedirs(OUT + ".chunks", exist_ok=True)
    regs = []
    for l in open(REF + ".fai"):
        c, L = l.split()[0], int(l.split()[1])
        for s in range(0, L, 15_000_000):
            regs.append(f"{c}:{s + 1}-{min(L, s + 15_000_000)}")
    def call_chunk(a):
        i, reg = a; o = f"{OUT}.chunks/{i:04d}.bcf"
        sh(f"bcftools mpileup -f {REF} -r '{reg}' -q 25 -Q 30 --max-depth 2000 -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP -Ou {bam} 2>/dev/null"
           f" | bcftools call -m -v -Ob -o {o} 2>/dev/null")
        return o
    with ThreadPoolExecutor(T) as ex:
        outs = list(ex.map(call_chunk, enumerate(regs)))
    open(OUT + ".chunks/list.txt", "w").write("\n".join(outs) + "\n")
    sh(f"bcftools concat -f {OUT}.chunks/list.txt -Oz -o {raw} && bcftools index -t {raw} && rm -r {OUT}.chunks")

hdr = sh(f"bcftools view -h {raw}").splitlines()
q = "%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%GT:%DP:%AD:%ADF:%ADR]\n"
lines = sh(f"bcftools view -m2 -M2 {raw} | bcftools query -f '{q}'").splitlines()
dps = []
for l in lines:
    dp = l.split("\t")[5].split(":")[1]
    if dp not in (".", "0") and int(dp) >= 3: dps.append(int(dp))
med = sorted(dps)[len(dps) // 2] if dps else 0
sample = hdr[-1].split("\t")[-1]
head = [h for h in hdr[:-1] if h.startswith("##fileformat") or h.startswith("##contig")] + [
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="sum AD">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="allele depths">', '##INFO=<ID=FAIL,Number=.,Type=String,Description="project QC failures">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"]
fq = open(OUT + ".qual30.vcf", "w"); fp = open(OUT + ".projectqc.vcf", "w"); fn = open(OUT + ".projectqc_nodepth.vcf", "w")
fq.write("\n".join(head) + "\n"); fp.write("\n".join(head) + "\n"); fn.write("\n".join(head) + "\n")
nq = npass = nnd = 0; reasons = {}
for l in lines:
    p = l.split("\t"); c, pos, r, a, qual = p[0], p[1], p[2], p[3], float(p[4])
    gt, dp, ad, adf, adr = p[5].split(":")
    if gt in ("./.", "0/0", ".") or ad == ".": continue
    ad = [int(x) for x in ad.split(",")]; adf = [int(x) for x in adf.split(",")]; adr = [int(x) for x in adr.split(",")]
    n = sum(ad); k = ad[1]; af = k / n if n else 0
    bp = binom_two_sided(k, n) if gt in ("0/1", "1/0") else 1.0
    why = []
    if qual < 30: why.append("qual<30")
    if k < 3: why.append("alt<3")
    if adf[1] < 1 or adr[1] < 1: why.append("one_strand")
    if af < 0.25: why.append("af<0.25")
    if bp < 0.01: why.append("allele_balance")
    if med and not (0.5 * med <= n <= 2 * med): why.append("depth_outlier")
    if c in ("chrX", "X") and sex == "M" and gt in ("0/1", "1/0"): why.append("het_X_male")
    for w in why: reasons[w] = reasons.get(w, 0) + 1
    rec = f"{c}\t{pos}\t.\t{r}\t{a}\t{qual:.1f}\tPASS\t{'FAIL=' + ','.join(why) if why else '.'}\tGT:DP:AD\t{gt}:{n}:{ad[0]},{ad[1]}\n"
    if qual >= 30: fq.write(rec); nq += 1
    if not why: fp.write(rec); npass += 1
    if not [w for w in why if w != "depth_outlier"]: fn.write(rec); nnd += 1
fq.close(); fp.close(); fn.close()
for k in ("qual30", "projectqc", "projectqc_nodepth"):
    sh(f"bgzip -f {OUT}.{k}.vcf && tabix -f -p vcf {OUT}.{k}.vcf.gz")
with open(OUT + ".callstats.tsv", "w") as f:
    f.write(f"median_dp_records_dp_ge3\t{med}\nn_biallelic_nonref\t{len(lines)}\nn_qual30\t{nq}\nn_projectqc\t{npass}\nn_projectqc_nodepth\t{nnd}\n")
    for k, v in sorted(reasons.items()): f.write(f"fail_{k}\t{v}\n")
print(OUT, "depth", info["mean_target_depth"], "sex", sex, "median DP", med, "qual30", nq, "projectqc", npass, flush=True)
