#!/usr/bin/env python3
"""MHC track, step 6: pooled allele read counts at the nine Lindo 2016 Table 4 HLA-DQA1 SNPs, by arm (AGGREGATE ONLY: counts are
summed over the 23 Prince Rupert Harbour exome libraries in memory; no per-library allele count is written anywhere).
Filters: 'replication' = MAPQ>=30, BQ>=20, duplicates kept (the filter of results/lit_validation/hla_dqa1_table4_replication.tsv);
         'track'       = MAPQ>=25, BQ>=20, duplicates removed (samtools markdup survivors; the filter used in the rest of this track);
         'excluded'    = reads covering the site with MAPQ<25, BQ>=20 (multi-mapping reads excluded by both filters above);
         'all_MAPQ'    = every primary mapped read covering the site with BQ>=20, duplicates kept (no mapping-quality filter).
n_libraries_with_ancestral_reads / _derived_reads are counts of libraries (aggregate), not genotypes.
Sites: hs37d5 and GRCh38 positions from dbSNP (esummary); CHM13 / CN1 positions from mhc_00d (pairwise alignment to GRCh38).
Usage: mhc_06_dqa1_table4.py <stage1_dir> <out_tsv>"""
import sys, os, collections
import pandas as pd, pysam
s1, outf = sys.argv[1], sys.argv[2]
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
rep = pd.read_csv(f"{R}/results/lit_validation/hla_dqa1_table4_replication.tsv", sep="\t").set_index("rsid")
sites = {}
for b in ("hs37d5", "grch38"):
    for l in open(f"dqa1/sites.{b}.bed"):
        c, s, e, rs = l.split(); sites[(b, rs)] = (c, int(s))
t2t = pd.read_csv("dqa1/sites.t2t.tsv", sep="\t")
for r in t2t.itertuples(): sites[(r.build, r.rsid)] = (r.chrom, int(r.pos0))
REF = {"hs37d5": f"{R}/refs/hs37d5/hs37d5.fa", "grch38": f"{R}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna",
       "chm13": f"{R}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa", "cn1": f"{R}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa"}
BUILD = {"hs37d5": "hs37d5", "chm13_to_hs37d5": "hs37d5", "cn1_to_hs37d5": "hs37d5", "grch38": "grch38", "chm13_to_grch38": "grch38",
         "cn1_to_grch38": "grch38", "chm13": "chm13", "cn1": "cn1"}
libs = sorted(d for d in os.listdir(s1) if d.startswith("Lindo"))
assert len(libs) == 23
refbase = {k: pysam.FastaFile(REF[k[0]]).fetch(v[0], v[1], v[1] + 1).upper() for k, v in sites.items()}
cnt = collections.defaultdict(collections.Counter); ncov = collections.defaultdict(set); nal = collections.defaultdict(set)
for arm, b in BUILD.items():
    for lib in libs:
        kept = set(pd.read_parquet(f"{s1}/{lib}/{arm}.reads.parquet", columns=["name", "kept"]).query("kept").name)
        with pysam.AlignmentFile(f"{s1}/win/{lib}.{arm}.win.bam") as f:
            for rs in rep.index:
                c, p = sites[(b, rs)]
                for r in f.fetch(c, p, p + 1):
                    if r.is_unmapped: continue
                    qp = next((q for q, rp in r.get_aligned_pairs(matches_only=True) if rp == p), None)
                    if qp is None or r.query_qualities[qp] < 20: continue
                    base = r.query_sequence[qp].upper(); mq = r.mapping_quality
                    for filt, ok in (("replication_MAPQ30_BQ20_dups_kept", mq >= 30), ("track_MAPQ25_BQ20_dedup", mq >= 25 and r.query_name in kept),
                                     ("excluded_MAPQlt25_BQ20_dups_kept", mq < 25), ("all_MAPQ_BQ20_dups_kept", True)):
                        if ok: cnt[(arm, rs, filt)][base] += 1; ncov[(arm, rs, filt)].add(lib); nal[(arm, rs, filt, base)].add(lib)
rows = []
for arm, b in BUILD.items():
    for rs in rep.index:
        for filt in ("replication_MAPQ30_BQ20_dups_kept", "track_MAPQ25_BQ20_dedup", "excluded_MAPQlt25_BQ20_dups_kept", "all_MAPQ_BQ20_dups_kept"):
            c = cnt[(arm, rs, filt)]; anc, der = rep.loc[rs, "anc"], rep.loc[rs, "der"]
            a, d = c[anc], c[der]; o = sum(c.values()) - a - d
            rows.append(dict(arm=arm, coordinate_build=b, rsid=rs, chrom=sites[(b, rs)][0], pos_1based=sites[(b, rs)][1] + 1, reference_base=refbase[(b, rs)],
                             ancestral_allele=anc, derived_allele=der, paper_PRH_derived_freq=rep.loc[rs, "paper_PRH"], filter=filt, n_libraries_pooled=len(libs),
                             n_libraries_with_reads=len(ncov[(arm, rs, filt)]), n_libraries_with_ancestral_reads=len(nal[(arm, rs, filt, anc)]),
                             n_libraries_with_derived_reads=len(nal[(arm, rs, filt, der)]), reads_ancestral=a, reads_derived=d, reads_other=o,
                             pooled_read_derived_fraction=round(d / (a + d), 4) if a + d else None))
pd.DataFrame(rows).to_csv(outf, sep="\t", index=False)
print(pd.DataFrame(rows).query("filter=='replication_MAPQ30_BQ20_dups_kept'").pivot(index="rsid", columns="arm", values=["reads_ancestral", "reads_derived"]).to_string())
