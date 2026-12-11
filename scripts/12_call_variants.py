#!/usr/bin/env python3
"""Damage-aware joint variant calling on T2T coordinates (CHM13 or CN1) for the raw American aDNA libraries.

prep   (per sample): MAPQ>=25 primary reads -> samtools markdup -s (duplicates removed) -> bamUtil trimBam --clip 3/3
                     (soft-clip 3 bp at both read ends, where post-mortem C->T / G->A is concentrated) -> index;
                     sex from chrX / autosome read ratio (chrY reads reported, PARs masked in both references).
call   (genome split into ~200 chunks, parallel): bcftools mpileup -q 25 -Q 30 -a AD,ADF,ADR,DP | bcftools call -m -v
filter (python): per-genotype project QC
         alt reads >= 3, alt reads on both strands, alt allele fraction >= 0.25, het allele-balance binomial p >= 0.01,
         depth within 0.5-2x the sample's median depth at called sites, no heterozygous chrX calls in males,
         site QUAL >= 30.
       flags (kept, not removed): C>T/G>A transition (damage-susceptible), segmental duplication, censat/satellite,
         'new sequence' (absent from hs37d5/GRCh38 or the other T2T), excess heterozygosity (>= 80% of called
         non-ref genotypes heterozygous across >= 5 samples: paralogue signal).
Usage: 12_call_variants.py prep <sample> <ref> <full_dir>
       12_call_variants.py call <ref> <full_dir> <threads>
       12_call_variants.py filter <ref> <full_dir>
"""
import collections, gzip, math, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
REFS = {"chm13": f"{ROOT}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa",
        "cn1": f"{ROOT}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa"}
NEWSEQ = {"chm13": ["chains/chm13v2-hs37d5.commit_source.bed", "chains/chm13v2-grch38.commit_source.bed"],
          "cn1": ["chains/cn1-hs37d5.selfbuilt.commit_source.bed", "chains/cn1-grch38.selfbuilt.commit_source.bed"]}
OTHER_T2T = {"chm13": "chains/chm13-cn1.targetgaps.bed", "cn1": "chains/cn1-chm13.selfbuilt.commit_source.bed"}


def sh(cmd):
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout


def sex_call(ry):
    """chrY / autosome read-density ratio (PARs masked). Males ~0.03-0.10, females ~0.0003 in these data."""
    return "M" if ry >= 0.03 else ("F" if ry <= 0.003 else "ambiguous")


def prep(S, ref, full):
    d = f"{full}/vc/{ref}/bams"; os.makedirs(d, exist_ok=True)
    src = f"{full}/bams/{S}/{S}.{ref}.bam"; o = f"{d}/{S}.bam"
    if os.path.exists(o + ".bai"):
        return
    sh(f"samtools view -u -@4 -F 0x904 -q 25 {src} | samtools markdup -@4 -s -r - {d}/{S}.dedup.bam 2> {d}/{S}.markdup.txt")
    sh(f"bam trimBam {d}/{S}.dedup.bam {d}/{S}.clip.bam 3 --clip > {d}/{S}.trimbam.log 2>&1 && "
       f"samtools sort -@4 -o {o} {d}/{S}.clip.bam && samtools index {o} && rm {d}/{S}.dedup.bam {d}/{S}.clip.bam")
    st = sh(f"samtools idxstats {o}")
    cnt = {l.split()[0]: int(l.split()[2]) for l in st.splitlines()}
    ln = {l.split()[0]: int(l.split()[1]) for l in st.splitlines()}
    auto = sum(cnt.get(f"chr{i}", 0) for i in range(1, 23)); autol = sum(ln.get(f"chr{i}", 0) for i in range(1, 23))
    rx = (cnt.get("chrX", 0) / ln["chrX"]) / (auto / autol) if auto else float("nan")
    ry = (cnt.get("chrY", 0) / ln["chrY"]) / (auto / autol) if auto else float("nan")
    with open(f"{d}/{S}.sex.tsv", "w") as f:
        f.write(f"{S}\t{auto}\t{rx:.4f}\t{ry:.4f}\t{sex_call(ry)}\n")


def call_chunk(args):
    ref, full, reg, i = args
    d = f"{full}/vc/{ref}"; o = f"{d}/chunks/{i:04d}.bcf"
    if os.path.exists(o + ".done"):
        return o
    sh(f"bcftools mpileup -f {REFS[ref]} -b {d}/bamlist.txt -r {reg} -q 25 -Q 30 --max-depth 2000 "
       f"-a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP -Ou 2>/dev/null | bcftools call -m -v -Ob -o {o} 2>/dev/null")
    open(o + ".done", "w").close()
    return o


def call(ref, full, threads):
    d = f"{full}/vc/{ref}"; os.makedirs(f"{d}/chunks", exist_ok=True)
    bams = sorted(f"{d}/bams/{f}" for f in os.listdir(f"{d}/bams") if f.endswith(".bam"))
    open(f"{d}/bamlist.txt", "w").write("\n".join(bams) + "\n")
    regs = []
    for l in open(REFS[ref] + ".fai"):
        c, L = l.split()[0], int(l.split()[1])
        for s in range(0, L, 15_000_000):
            regs.append(f"{c}:{s + 1}-{min(L, s + 15_000_000)}")
    with ProcessPoolExecutor(threads) as ex:
        outs = list(ex.map(call_chunk, [(ref, full, r, i) for i, r in enumerate(regs)]))
    sh(f"bcftools concat -Oz -o {d}/{ref}.raw.vcf.gz {' '.join(outs)} && bcftools index -t {d}/{ref}.raw.vcf.gz")


def load_iv(paths):
    iv = collections.defaultdict(list)
    for p in paths:
        p = f"{ROOT}/{p}" if not p.startswith("/") else p
        if not os.path.exists(p):
            continue
        for l in open(p):
            q = l.split("\t")
            iv[q[0]].append((int(q[1]), int(q[2])))
    return {c: merge_intervals(v) for c, v in iv.items()}


def merge_intervals(intervals):
    """Merge overlapping/touching BED intervals (0-based, half-open)."""
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def in_iv(iv, c, pos):
    import bisect
    v = iv.get(c)
    if not v:
        return False
    # VCF POS is 1-based; query its 0-based base in the merged BED intervals.
    base = pos - 1
    i = bisect.bisect_right(v, (base, float("inf"))) - 1
    return i >= 0 and v[i][0] <= base < v[i][1]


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


def filt(ref, full):
    d = f"{full}/vc/{ref}"
    sex = {}
    for f in os.listdir(f"{d}/bams"):
        if f.endswith(".sex.tsv"):
            p = open(f"{d}/bams/{f}").read().split("\t"); sex[p[0]] = sex_call(float(p[3]))
    ann = f"{ROOT}/annot/chm13" if ref == "chm13" else None
    sd = load_iv([f"{ann}/chm13v2.0_SD.bed"]) if ann else {}
    cen = load_iv([f"{ann}/chm13v2.0_censat_v2.1.bed"]) if ann else {}
    new = load_iv(NEWSEQ[ref]); oth = load_iv([OTHER_T2T[ref]])
    # sample median depth at called sites (DP>0)
    q = "%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%GT:%DP:%AD:%ADF:%ADR]\n"
    samples = sh(f"bcftools query -l {d}/{ref}.raw.vcf.gz").split()
    dps = collections.defaultdict(list)
    lines = sh(f"bcftools view -m2 -M2 {d}/{ref}.raw.vcf.gz | bcftools query -f '{q}'").splitlines()
    for l in lines:
        p = l.split("\t")
        for s, g in zip(samples, p[5:]):
            dp = g.split(":")[1]
            # median over COVERED sites (DP >= 3, where a call is possible at all); a median over all records is
            # dominated by 1-2x off-target positions in exome captures and would reject every on-target genotype
            if dp not in (".", "0") and int(dp) >= 3:
                dps[s].append(int(dp))
    med = {s: sorted(v)[len(v) // 2] if v else 0 for s, v in dps.items()}
    out = gzip.open(f"{d}/{ref}.genotypes.filtered.tsv.gz", "wt")
    out.write("chrom\tpos\tref\talt\tqual\tsample\tsex\tgt\tdp\tref_reads\talt_reads\talt_fwd\talt_rev\taf\tbinom_p\t"
              "pass\tfail_reasons\tdamage_susceptible\tsegdup\tcensat\tnew_vs_GRC\tabsent_other_T2T\n")
    site_rows = []
    for l in lines:
        p = l.split("\t"); c, pos, r, a, qual = p[0], int(p[1]), p[2], p[3], float(p[4])
        flags = dict(damage_susceptible=int(len(r) == 1 and len(a) == 1 and (r + a) in ("CT", "GA")),
                     segdup=int(in_iv(sd, c, pos)), censat=int(in_iv(cen, c, pos)),
                     new_vs_GRC=int(in_iv(new, c, pos)), absent_other_T2T=int(in_iv(oth, c, pos)))
        gts = []
        for s, g in zip(samples, p[5:]):
            gt, dp, ad, adf, adr = g.split(":")
            if gt in ("./.", "0/0", ".") or ad == ".":
                continue
            ad = [int(x) for x in ad.split(",")]; adf = [int(x) for x in adf.split(",")]; adr = [int(x) for x in adr.split(",")]
            n = sum(ad); k = ad[1]; af = k / n if n else 0
            bp = binom_two_sided(k, n) if gt in ("0/1", "1/0") else 1.0
            why = []
            if qual < 30: why.append("qual<30")
            if k < 3: why.append("alt<3")
            if adf[1] < 1 or adr[1] < 1: why.append("one_strand")
            if af < 0.25: why.append("af<0.25")
            if bp < 0.01: why.append("allele_balance")
            m = med.get(s, 0)
            if m and not (0.5 * m <= n <= 2 * m): why.append("depth_outlier")
            if c == "chrX" and sex.get(s) == "M" and gt in ("0/1", "1/0"): why.append("het_X_male")
            gts.append((s, gt, n, ad[0], k, adf[1], adr[1], af, bp, not why, ",".join(why)))
        npass = [g for g in gts if g[9]]
        het = sum(1 for g in npass if g[1] in ("0/1", "1/0"))
        exhet = int(len(npass) >= 5 and het / len(npass) >= 0.8)
        for g in gts:
            out.write("\t".join(map(str, [c, pos, r, a, qual, g[0], sex.get(g[0], "?"), g[1], g[2], g[3], g[4], g[5], g[6],
                                          round(g[7], 3), f"{g[8]:.3g}", int(g[9]), g[10] or "-", *flags.values()])) + "\n")
        if npass:
            site_rows.append((c, pos, r, a, qual, len(npass), het, exhet, flags))
    out.close()
    with open(f"{d}/{ref}.pass_sites.vcf", "w") as o:
        o.write("##fileformat=VCFv4.2\n")
        for l in open(REFS[ref] + ".fai"):
            o.write(f"##contig=<ID={l.split()[0]},length={l.split()[1]}>\n")
        for k in ("NPASS", "NHET"):
            o.write(f"##INFO=<ID={k},Number=1,Type=Integer,Description=\"{k}\">\n")
        for k in ("EXHET", "DAMAGE", "SEGDUP", "CENSAT", "NEWGRC", "ABSENT_OTHER_T2T"):
            o.write(f"##INFO=<ID={k},Number=0,Type=Flag,Description=\"{k}\">\n")
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, pos, r, a, qual, n, h, ex, fl in site_rows:
            info = [f"NPASS={n}", f"NHET={h}"] + (["EXHET"] if ex else [])
            info += [k for k, v in zip(("DAMAGE", "SEGDUP", "CENSAT", "NEWGRC", "ABSENT_OTHER_T2T"), fl.values()) if v]
            o.write(f"{c}\t{pos}\t.\t{r}\t{a}\t{qual:.1f}\tPASS\t{';'.join(info)}\n")
    sh(f"bgzip -f {d}/{ref}.pass_sites.vcf && tabix -f -p vcf {d}/{ref}.pass_sites.vcf.gz")
    print(ref, "sites passing in >=1 sample:", len(site_rows), "median depth:", med, flush=True)


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "prep":
        prep(sys.argv[2], sys.argv[3], sys.argv[4])
    elif m == "call":
        call(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        filt(sys.argv[2], sys.argv[3])
