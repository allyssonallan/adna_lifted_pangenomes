#!/usr/bin/env python3
"""Compare direct-to-GRC vs CHM13 vs levioSAM2 CHM13->GRC alignments for ancient-DNA subsets.

Arms per sample (BAMs in bams/<sample>/):
  direct_hs37d5      : bwa aln -> hs37d5                      (what the cohort studies did)
  direct_grch38      : bwa aln -> GRCh38 no-alt analysis set   (lh3-recommended GRCh38)
  direct_chm13       : bwa aln -> T2T-CHM13v2.0 analysis set
  lift_hs37d5        : direct_chm13 lifted to hs37d5 with levioSAM2 (+ bwa aln re-alignment of deferred reads)
  lift_grch38        : direct_chm13 lifted to GRCh38

Outputs (results/):
  arm_summary.tsv            reads / mapped / MAPQ>=Q per arm (primary alignments, nuclear chromosomes only)
  read_concordance.tsv       per-read fate direct vs lifted (same locus / moved / gained / lost / both unplaced)
  source_only_loci.tsv        MAPQ>=Q CHM13 reads inside CHM13 regions that have no counterpart in hg19 / GRCh38
  source_only_top_regions.tsv the unliftable CHM13 regions receiving the most reads
  clinvar_panel.tsv          MAPQ>=Q reads overlapping ClinVar 2-star P/LP sites and gene spans (GRCh37 arms)
"""
import argparse
import collections
import os
import subprocess

import pandas as pd
import pysam

NUCLEAR_B37 = {str(i) for i in range(1, 23)} | {"X", "Y"}
NUCLEAR_UCSC = {f"chr{c}" for c in NUCLEAR_B37}


def nuclear(ref):
    return ref in NUCLEAR_B37 or ref in NUCLEAR_UCSC


def scan(bam, q):
    """Return counters and a {qname: (chrom, pos, mapq)} dict of primary mapped nuclear reads."""
    c = collections.Counter()
    loc = {}
    with pysam.AlignmentFile(bam) as f:
        for r in f.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary:
                continue
            c["reads"] += 1
            if r.is_unmapped:
                continue
            c["mapped_any"] += 1
            if not nuclear(r.reference_name):
                c["mapped_non_nuclear"] += 1
                continue
            c["mapped_nuclear"] += 1
            if r.mapping_quality >= q:
                c[f"nuclear_mapq{q}"] += 1
                c["nm_sum"] += r.get_tag("NM") if r.has_tag("NM") else 0
            loc[r.query_name] = (r.reference_name, r.reference_start, r.mapping_quality)
    return c, loc


def count_in_bed(bam, bed, q):
    out = subprocess.run(["samtools", "view", "-c", "-F", "0x904", "-q", str(q), "-L", bed, bam],
                         capture_output=True, text=True, check=True)
    return int(out.stdout.strip())


def concordance(direct, lifted, q, tol=10):
    cats = collections.Counter()
    for n in set(direct) | set(lifted):
        d, l = direct.get(n), lifted.get(n)
        dq = d is not None and d[2] >= q
        lq = l is not None and l[2] >= q
        if dq and lq:
            same = d[0] == l[0] and abs(d[1] - l[1]) <= tol
            cats["both_confident_same_locus" if same else "both_confident_different_locus"] += 1
        elif lq:
            cats["gained_by_lift"] += 1
        elif dq:
            cats["lost_by_lift"] += 1
        else:
            cats["neither_confident"] += 1
    return cats


def top_regions(bam, bed, q, n=15):
    rows = []
    with pysam.AlignmentFile(bam) as f:
        for line in open(bed):
            ch, s, e = line.split()[:3]
            s, e = int(s), int(e)
            k = sum(1 for r in f.fetch(ch, s, e)
                    if not (r.is_secondary or r.is_supplementary) and r.mapping_quality >= q
                    and r.reference_start >= s)
            if k:
                rows.append((ch, s, e, e - s, k))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "length_bp", "reads"])
    df["reads_per_Mb"] = df.reads / (df.length_bp / 1e6)
    return df.sort_values("reads", ascending=False).head(n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.join(os.path.dirname(__file__), ".."))
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--mapq", type=int, default=25)
    ap.add_argument("--bams", default="bams", help="BAM root under --root")
    ap.add_argument("--src", default="chm13", help="source genome label used in BAM names (chm13 | cn1)")
    ap.add_argument("--unl-h37", default="chains/chm13v2-hs37d5.commit_source.bed", help="source regions absent from GRCh37")
    ap.add_argument("--unl-h38", default="chains/chm13v2-grch38.commit_source.bed", help="source regions absent from GRCh38")
    ap.add_argument("--out", default=None, help="results subdir (default: --bams)")
    a = ap.parse_args()
    R, q = a.root, a.mapq
    arms = {
        "direct_hs37d5": "{s}.hs37d5.bam",
        "direct_grch38": "{s}.grch38.bam",
        f"direct_{a.src}": "{s}." + a.src + ".bam",
        "lift_hs37d5": "{s}." + a.src + "_to_hs37d5-final.bam",
        "lift_grch38": "{s}." + a.src + "_to_grch38-final.bam",
    }
    unl = {"hg19/GRCh37": f"{R}/{a.unl_h37}", "GRCh38": f"{R}/{a.unl_h38}"}
    summ, conc, only, tops, clin = [], [], [], [], []
    for s in a.samples:
        locs = {}
        for arm, pat in arms.items():
            bam = f"{R}/{a.bams}/{s}/{pat.format(s=s)}"
            if not os.path.exists(bam):
                continue
            c, locs[arm] = scan(bam, q)
            nq = c[f"nuclear_mapq{q}"]
            summ.append({"sample": s, "arm": arm, "reads": c["reads"], "mapped_any": c["mapped_any"],
                         "mapped_nuclear": c["mapped_nuclear"], f"nuclear_mapq{q}": nq,
                         f"pct_nuclear_mapq{q}": round(100 * nq / c["reads"], 3) if c["reads"] else None,
                         f"mean_NM_mapq{q}": round(c["nm_sum"] / nq, 4) if nq else None})
        for d, l in [("direct_hs37d5", "lift_hs37d5"), ("direct_grch38", "lift_grch38")]:
            if d in locs and l in locs:
                for k, v in concordance(locs[d], locs[l], q).items():
                    conc.append({"sample": s, "comparison": f"{d} vs {l}", "category": k, "reads": v})
        chm = f"{R}/{a.bams}/{s}/{s}.{a.src}.bam"
        if os.path.exists(chm):
            tot = sum(1 for v in locs[f"direct_{a.src}"].values() if v[2] >= q)
            for lab, bed in unl.items():
                k = count_in_bed(chm, bed, q)
                only.append({"sample": s, "absent_from": lab, f"{a.src}_nuclear_mapq{q}": tot,
                             f"reads_in_{a.src}_only_regions": k, "pct": round(100 * k / tot, 4) if tot else None})
            t = top_regions(chm, unl["hg19/GRCh37"], q)
            t.insert(0, "sample", s)
            tops.append(t)
        for arm in ("direct_hs37d5", "lift_hs37d5"):
            bam = f"{R}/{a.bams}/{s}/{arms[arm].format(s=s)}"
            if os.path.exists(bam):
                clin.append({"sample": s, "arm": arm,
                             "reads_on_clinvar_sites": count_in_bed(bam, f"{R}/annot/clinvar_plp2star_sites.b37.bed", q),
                             "reads_in_clinvar_gene_spans": count_in_bed(bam, f"{R}/annot/clinvar_plp2star_gene_spans.b37.bed", q)})
    OUT = f"{R}/results/{a.out or a.bams}"
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(summ).to_csv(f"{OUT}/arm_summary.tsv", sep="\t", index=False)
    pd.DataFrame(conc).to_csv(f"{OUT}/read_concordance.tsv", sep="\t", index=False)
    pd.DataFrame(only).to_csv(f"{OUT}/source_only_loci.tsv", sep="\t", index=False)
    if tops:
        pd.concat(tops).to_csv(f"{OUT}/source_only_top_regions.tsv", sep="\t", index=False)
    pd.DataFrame(clin).to_csv(f"{OUT}/clinvar_panel.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
