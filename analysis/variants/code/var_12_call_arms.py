#!/usr/bin/env python3
"""Six-arm extension of 12_call_variants.py: the SAME caller, filters and per-genotype QC, applied to the direct
GRC BAMs and the levioSAM2-lifted BAMs (GRCh37 = hs37d5 and GRCh38 coordinates).

Commands and thresholds are copied from 12_call_variants.py (prep / call / filter). Differences, none of which touch
a QC rule:
  * input BAM and reference are chosen per arm (ARMS below); output goes to <out>/vc/<arm>/ in the workspace;
  * chromosome names follow the build (hs37d5: 1..22,X,Y; GRCh38/CHM13: chr1..chrX);
  * site flags that exist only on CHM13 (censat, new sequence, absent from other T2T) are replaced by the
    build-matched GIAB v3.6 strata 'segdups' and 'lowmappability' (flags only, never used to reject a genotype);
  * binom_two_sided is memoised (identical values);
  * prep_all runs the per-library prep with a concurrency cap and logs MemFree / ZFS ARC before every launch
    (waits while MemFree < 120 GiB).
Usage: var_12_call_arms.py prep <sample> <arm> <out>
       var_12_call_arms.py prep_all <arm,arm,...> <out> <concurrent_jobs>
       var_12_call_arms.py call <arm> <out> <threads>
       var_12_call_arms.py filter <arm> <out>
"""
import collections, functools, gzip, math, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
PACK = f"{HERE}/packdir/pack"
FA = {"hs37d5": f"{R}/refs/hs37d5/hs37d5.fa",
      "grch38": f"{R}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna",
      "chm13": f"{R}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa"}
# arm -> (build, BAM suffix in R/full/bams/<LIB>/<LIB>.<suffix>.bam)
ARMS = {"hs37d5_direct": ("hs37d5", "hs37d5"),
        "hs37d5_from_chm13": ("hs37d5", "chm13_to_hs37d5-final"),
        "hs37d5_from_cn1": ("hs37d5", "cn1_to_hs37d5-final"),
        "grch38_direct": ("grch38", "grch38"),
        "grch38_from_chm13": ("grch38", "chm13_to_grch38-final"),
        "grch38_from_cn1": ("grch38", "cn1_to_grch38-final"),
        "chm13_check": ("chm13", "chm13")}          # validation of this script against the existing CHM13 run
PFX = {"hs37d5": "", "grch38": "chr", "chm13": "chr"}


def sh(cmd):
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout


def mem():
    free = next(int(l.split()[1]) for l in open("/proc/meminfo") if l.startswith("MemFree")) / 2 ** 20
    arc = next(int(l.split()[2]) for l in open("/proc/spl/kstat/zfs/arcstats") if l.startswith("size ")) / 2 ** 30
    return free, arc


def sex_call(ry):
    """chrY / autosome read-density ratio (PARs masked). Males ~0.03-0.10, females ~0.0003 in these data."""
    return "M" if ry >= 0.03 else ("F" if ry <= 0.003 else "ambiguous")


def prep(S, arm, out):
    build, suf = ARMS[arm]; px = PFX[build]
    d = f"{out}/vc/{arm}/bams"; os.makedirs(d, exist_ok=True)
    src = f"{R}/full/bams/{S}/{S}.{suf}.bam"; o = f"{d}/{S}.bam"
    if os.path.exists(o + ".bai") and os.path.exists(f"{d}/{S}.sex.tsv"):
        return
    # Same three tools and options as 12_call_variants.py (samtools view -F 0x904 -q 25 | samtools markdup -s -r ;
    # bam trimBam 3 --clip ; samtools sort). Only the plumbing differs, because the shared host was I/O- and
    # CPU-saturated: markdup writes uncompressed BAM to a pipe that trimBam reads ('-.ubam'; bamUtil reads a BAM
    # *file* ~7x slower than a stream), trimBam writes into a named pipe read by samtools sort, and sort keeps its
    # buffer in memory (-m 2G x 4 threads), so each library-arm BAM is written to disk once instead of three times.
    # Records are identical to the original procedure (md5 of all records vs the existing CHM13 calling BAMs of
    # Lindo163 and Lindo125).
    tl = f"{d}/{S}.trimbam.log"
    if os.path.exists(f"{d}/{S}.clip.bam") and os.path.exists(tl) and "records written" in open(tl).read():
        sh(f"samtools sort -@4 -m 2G -o {o} {d}/{S}.clip.bam && samtools index {o} && rm {d}/{S}.clip.bam")   # resume
    else:
        for f in (f"{d}/{S}.dedup.bam", f"{d}/{S}.clip.bam", f"{d}/{S}.fifo.clip.bam"):
            if os.path.exists(f):
                os.remove(f)
        sh(f"mkfifo {d}/{S}.fifo.clip.bam && "
           f"( samtools view -u -@4 -F 0x904 -q 25 {src} | samtools markdup -@2 -s -r -u -T {d}/{S}.mdtmp - - 2> {d}/{S}.markdup.txt "
           f"| bam trimBam -.ubam {d}/{S}.fifo.clip.bam 3 --clip > {tl} 2>&1 & "
           f"samtools sort -@4 -m 2G -o {o} {d}/{S}.fifo.clip.bam; rc=$?; wait; rm -f {d}/{S}.fifo.clip.bam; exit $rc ) && "
           f"grep -q 'records written' {tl} && samtools quickcheck {o} && samtools index {o}")
        # completeness check: every read markdup kept must be in the sorted BAM
        w = int(next(l.split()[1] for l in open(f"{d}/{S}.markdup.txt") if l.startswith("WRITTEN:")))
        n = sum(int(l.split()[2]) + int(l.split()[3]) for l in sh(f"samtools idxstats {o}").splitlines())
        assert w == n, f"{S} {arm}: markdup wrote {w} but sorted BAM has {n}"
    st = sh(f"samtools idxstats {o}")
    cnt = {l.split()[0]: int(l.split()[2]) for l in st.splitlines()}
    ln = {l.split()[0]: int(l.split()[1]) for l in st.splitlines()}
    auto = sum(cnt.get(f"{px}{i}", 0) for i in range(1, 23)); autol = sum(ln.get(f"{px}{i}", 0) for i in range(1, 23))
    rx = (cnt.get(f"{px}X", 0) / ln[f"{px}X"]) / (auto / autol) if auto else float("nan")
    ry = (cnt.get(f"{px}Y", 0) / ln[f"{px}Y"]) / (auto / autol) if auto else float("nan")
    with open(f"{d}/{S}.sex.tsv", "w") as f:
        f.write(f"{S}\t{auto}\t{rx:.4f}\t{ry:.4f}\t{sex_call(ry)}\n")


def prep_all(arms, out, jobs):
    libs = sorted(os.listdir(f"{R}/full/bams"))
    tasks = [(os.path.getsize(f"{R}/full/bams/{S}/{S}.{ARMS[a][1]}.bam"), S, a) for a in arms for S in libs]
    tasks.sort(reverse=True)
    log = open(f"{out}/logs/prep_progress.tsv", "a")

    def run(t):
        _, S, a = t
        while True:
            free, arc = mem()
            if free >= 120:
                break
            log.write(f"{time.strftime('%F %T')}\tWAIT\t{S}\t{a}\tMemFree_GiB={free:.0f}\tARC_GiB={arc:.0f}\n"); log.flush()
            time.sleep(60)
        t0 = time.time()
        try:
            prep(S, a, out); st = "OK"
        except subprocess.CalledProcessError as e:
            st = "FAIL:" + (e.stderr or "")[-300:].replace("\n", " ")
        free2, arc2 = mem()
        log.write(f"{time.strftime('%F %T')}\t{st}\t{S}\t{a}\tsec={time.time() - t0:.0f}\tMemFree_GiB_start={free:.0f}\t"
                  f"ARC_GiB_start={arc:.0f}\tMemFree_GiB_end={free2:.0f}\tARC_GiB_end={arc2:.0f}\n"); log.flush()
        return st

    with ThreadPoolExecutor(jobs) as ex:
        res = list(ex.map(run, tasks))
    print("prep_all", arms, "ok", sum(r == "OK" for r in res), "of", len(res), flush=True)


def call_chunk(args):
    arm, out, reg, i = args
    d = f"{out}/vc/{arm}"; o = f"{d}/chunks/{i:04d}.bcf"
    if os.path.exists(o + ".done"):
        return o
    sh(f"bcftools mpileup -f {FA[ARMS[arm][0]]} -b {d}/bamlist.txt -r {reg} -q 25 -Q 30 --max-depth 2000 "
       f"-a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP -Ou 2>/dev/null | bcftools call -m -v -Ob -o {o} 2>/dev/null")
    open(o + ".done", "w").close()
    return o


def call(arm, out, threads):
    d = f"{out}/vc/{arm}"; os.makedirs(f"{d}/chunks", exist_ok=True)
    bams = sorted(f"{d}/bams/{f}" for f in os.listdir(f"{d}/bams") if f.endswith(".bam") and ".fifo." not in f)
    assert len(bams) == 26 and all(os.path.exists(b + ".bai") for b in bams), bams
    open(f"{d}/bamlist.txt", "w").write("\n".join(bams) + "\n")
    regs = []
    for l in open(FA[ARMS[arm][0]] + ".fai"):
        c, L = l.split()[0], int(l.split()[1])
        for s in range(0, L, 15_000_000):
            regs.append(f"{c}:{s + 1}-{min(L, s + 15_000_000)}")
    free, arc = mem()
    print(time.strftime('%F %T'), "call", arm, "bams", len(bams), "chunks", len(regs), f"MemFree_GiB={free:.0f} ARC_GiB={arc:.0f}", flush=True)
    with ProcessPoolExecutor(threads) as ex:
        outs = list(ex.map(call_chunk, [(arm, out, r, i) for i, r in enumerate(regs)]))
    open(f"{d}/chunks.list", "w").write("\n".join(outs) + "\n")
    sh(f"bcftools concat -f {d}/chunks.list -Oz -o {d}/{arm}.raw.vcf.gz && bcftools index -t {d}/{arm}.raw.vcf.gz")
    free, arc = mem()
    print(time.strftime('%F %T'), "call done", arm, f"MemFree_GiB={free:.0f} ARC_GiB={arc:.0f}", flush=True)


def load_iv(paths):
    iv = collections.defaultdict(list)
    for p in paths:
        if not os.path.exists(p):
            continue
        for l in open(p):
            q = l.split("\t")
            iv[q[0]].append((int(q[1]), int(q[2])))
    return {c: sorted(v) for c, v in iv.items()}


def in_iv(iv, c, pos):
    import bisect
    v = iv.get(c)
    if not v:
        return False
    i = bisect.bisect_right(v, (pos, float("inf"))) - 1
    return any(v[j][0] < pos <= v[j][1] for j in range(max(0, i - 50), i + 1))


@functools.lru_cache(maxsize=None)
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


def filt(arm, out, raw=None):
    build = ARMS[arm][0]; xname = PFX[build] + "X"
    d = f"{out}/vc/{arm}"
    raw = raw or f"{d}/{arm}.raw.vcf.gz"
    sex = {}
    for f in os.listdir(f"{d}/bams"):
        if f.endswith(".sex.tsv"):
            p = open(f"{d}/bams/{f}").read().split("\t"); sex[p[0]] = sex_call(float(p[3]))
    sd = load_iv([f"{PACK}/{build}/strata/segdups.bed"])
    lm = load_iv([f"{PACK}/{build}/strata/lowmappability.bed"])
    # sample median depth at called sites (DP>0)
    q = "%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%GT:%DP:%AD:%ADF:%ADR]\n"
    samples = sh(f"bcftools query -l {raw}").split()
    dps = collections.defaultdict(list)
    lines = sh(f"bcftools view -m2 -M2 {raw} | bcftools query -f '{q}'").splitlines()
    for l in lines:
        p = l.split("\t")
        for s, g in zip(samples, p[5:]):
            dp = g.split(":")[1]
            # median over COVERED sites (DP >= 3, where a call is possible at all); a median over all records is
            # dominated by 1-2x off-target positions in exome captures and would reject every on-target genotype
            if dp not in (".", "0") and int(dp) >= 3:
                dps[s].append(int(dp))
    med = {s: sorted(v)[len(v) // 2] if v else 0 for s, v in dps.items()}
    with open(f"{d}/{arm}.median_depth.tsv", "w") as f:
        f.write("library\tsex_call\tmedian_depth_at_covered_called_sites\tn_sites_dp_ge3\n")
        for s in samples:
            f.write(f"{s}\t{sex.get(s, '?')}\t{med.get(s, 0)}\t{len(dps[s])}\n")
    o = gzip.open(f"{d}/{arm}.genotypes.filtered.tsv.gz", "wt", compresslevel=4)
    o.write("chrom\tpos\tref\talt\tqual\tsample\tsex\tgt\tdp\tref_reads\talt_reads\talt_fwd\talt_rev\taf\tbinom_p\t"
            "pass\tfail_reasons\tdamage_susceptible\tsegdup\tlowmap\n")
    site_rows = []
    for l in lines:
        p = l.split("\t"); c, pos, r, a, qual = p[0], int(p[1]), p[2], p[3], float(p[4])
        flags = dict(damage_susceptible=int(len(r) == 1 and len(a) == 1 and (r + a) in ("CT", "GA")),
                     segdup=int(in_iv(sd, c, pos)), lowmap=int(in_iv(lm, c, pos)))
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
            if c == xname and sex.get(s) == "M" and gt in ("0/1", "1/0"): why.append("het_X_male")
            gts.append((s, gt, n, ad[0], k, adf[1], adr[1], af, bp, not why, ",".join(why)))
        npass = [g for g in gts if g[9]]
        het = sum(1 for g in npass if g[1] in ("0/1", "1/0"))
        exhet = int(len(npass) >= 5 and het / len(npass) >= 0.8)
        for g in gts:
            o.write("\t".join(map(str, [c, pos, r, a, qual, g[0], sex.get(g[0], "?"), g[1], g[2], g[3], g[4], g[5], g[6],
                                        round(g[7], 3), f"{g[8]:.3g}", int(g[9]), g[10] or "-", *flags.values()])) + "\n")
        if npass:
            site_rows.append((c, pos, r, a, qual, len(npass), het, exhet, flags))
    o.close()
    with open(f"{d}/{arm}.pass_sites.vcf", "w") as o:
        o.write("##fileformat=VCFv4.2\n")
        for l in open(FA[build] + ".fai"):
            o.write(f"##contig=<ID={l.split()[0]},length={l.split()[1]}>\n")
        for k in ("NPASS", "NHET"):
            o.write(f"##INFO=<ID={k},Number=1,Type=Integer,Description=\"{k}\">\n")
        for k in ("EXHET", "DAMAGE", "SEGDUP", "LOWMAP"):
            o.write(f"##INFO=<ID={k},Number=0,Type=Flag,Description=\"{k}\">\n")
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, pos, r, a, qual, n, h, ex, fl in site_rows:
            info = [f"NPASS={n}", f"NHET={h}"] + (["EXHET"] if ex else [])
            info += [k for k, v in zip(("DAMAGE", "SEGDUP", "LOWMAP"), fl.values()) if v]
            o.write(f"{c}\t{pos}\t.\t{r}\t{a}\t{qual:.1f}\tPASS\t{';'.join(info)}\n")
    sh(f"bgzip -f {d}/{arm}.pass_sites.vcf && tabix -f -p vcf {d}/{arm}.pass_sites.vcf.gz")
    print(arm, "sites passing in >=1 sample:", len(site_rows), "median depth:", med, flush=True)


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "prep":
        prep(sys.argv[2], sys.argv[3], sys.argv[4])
    elif m == "prep_all":
        prep_all(sys.argv[2].split(","), sys.argv[3], int(sys.argv[4]))
    elif m == "call":
        call(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    else:
        filt(sys.argv[2], sys.argv[3], *(sys.argv[4:5]))
