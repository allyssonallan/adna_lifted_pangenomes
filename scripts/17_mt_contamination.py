#!/usr/bin/env python3
"""mtDNA contamination from haplogroup-diagnostic positions (consensus-based; cf. Green et al. 2008, Fu et al. 2013).

The chrM of every reference used here is rCRS. For each library (deduplicated, MAPQ>=30, BQ>=30 reads):
  * diagnostic sites = chrM positions with depth >= MIN_DP where the sample consensus allele (>= 70% of reads) differs
    from rCRS;
  * sites where post-mortem damage could create the rCRS allele from the sample allele are dropped: consensus C with
    rCRS T (C->T deamination) and consensus G with rCRS A (G->A);
  * contamination (rCRS-like source) = reads carrying the rCRS allele / (reads with consensus or rCRS allele), pooled
    over diagnostic sites, with a Wilson 95% CI; 'any_nonconsensus' = all non-consensus reads at those sites (upper
    bound, includes sequencing error).
Caveat: contaminants not sharing the rCRS allele at a site are only captured by the upper bound; a library whose
haplogroup is close to rCRS has few diagnostic sites (reported).
Usage: 17_mt_contamination.py <qc_dir> <out.tsv> [min_dp]
"""
import glob, math, os, sys
import pandas as pd, pysam

QC, OUT = sys.argv[1], sys.argv[2]
MIN_DP = int(sys.argv[3]) if len(sys.argv) > 3 else 10
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
REF = pysam.FastaFile(f"{ROOT}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa")
RCRS = REF.fetch("chrM").upper()


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 3
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0, c - h), min(1, c + h)


rows = []
for bam in sorted(glob.glob(f"{QC}/*/*.dedup.bam")):
    S = os.path.basename(bam).replace(".dedup.bam", "")
    if not os.path.exists(f"{QC}/{S}/{S}.qc_done.tsv"):
        continue  # library still being processed
    cov = []; k = n = other = 0; sites = 0
    with pysam.AlignmentFile(bam) as f:
        cnt = f.count_coverage("chrM", 0, len(RCRS), quality_threshold=30,
                               read_callback=lambda r: (not r.is_unmapped) and r.mapping_quality >= 30 and not r.is_duplicate)
    for i in range(len(RCRS)):
        c = {b: cnt[j][i] for j, b in enumerate("ACGT")}
        dp = sum(c.values()); cov.append(dp)
        if dp < MIN_DP:
            continue
        cons = max(c, key=c.get)
        if c[cons] / dp < 0.7 or cons == RCRS[i] or RCRS[i] not in "ACGT":
            continue
        if (cons, RCRS[i]) in (("C", "T"), ("G", "A")):
            continue
        sites += 1; k += c[RCRS[i]]; n += c[cons] + c[RCRS[i]]; other += dp - c[cons]
    p, lo, hi = wilson(k, n)
    tot = sum(cov) or 1
    rows.append({"sample": S, "mt_mean_depth": round(tot / len(RCRS), 1), "diagnostic_sites": sites,
                 "reads_rCRS_allele": k, "reads_informative": n, "contamination_rCRS_like": round(p, 4) if n else None,
                 "ci95_low": round(lo, 4) if n else None, "ci95_high": round(hi, 4) if n else None,
                 "upper_bound_any_nonconsensus": round(other / max(1, n + other - k), 4) if n else None})
    print(S, rows[-1]["mt_mean_depth"], sites, rows[-1]["contamination_rCRS_like"], flush=True)
pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
