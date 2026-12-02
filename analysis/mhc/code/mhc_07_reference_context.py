#!/usr/bin/env python3
"""MHC track, step 7: reference context tables.
 mhc_lift_bed_overlap.tsv        how much of the MHC (interval, CDS, sub-regions, each gene's CDS) lies in the levioSAM2 defer-target BED
                                 (lifted reads landing there are discarded and replaced by the direct-GRC record) and, on the T2T side,
                                 in the commit-source BED (reads there are committed as unliftable -> unmapped after the lift).
 mhc_reference_gene_content.tsv  presence / CDS size / model source of every requested gene in each reference annotation
 mhc_drb_c4_paralogue_evidence.tsv  RefSeq mRNA alignments (minimap2 -x splice) used to decide which HLA-DRB / C4 paralogues each reference carries
"""
import subprocess, sys, io
import pandas as pd
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", "."); out = sys.argv[1]
REQ = "HLA-A HLA-B HLA-C HLA-E HLA-F HLA-G HLA-DRA HLA-DRB1 HLA-DRB3 HLA-DRB4 HLA-DRB5 HLA-DQA1 HLA-DQA2 HLA-DQB1 HLA-DQB2 HLA-DPA1 HLA-DPB1 HLA-DMA HLA-DMB HLA-DOA HLA-DOB MICA MICB TAP1 TAP2 C4A C4B CYP21A2 TNXB C2 CFB TNF LTA".split()
def sh(c): return subprocess.run(c, shell=True, check=True, capture_output=True, text=True, executable="/bin/bash").stdout
def units(b):
    c, s, e = open(f"pack/{b}/strata/MHC.bed").read().split()[:3]
    u = [(c, int(s), int(e), "MHC")]
    for l in open(f"annot/{b}.subregions.bed"): f = l.split(); u.append((f[0], int(f[1]), int(f[2]), f[3]))
    for l in open(f"annot/{b}.cds.bed"):
        f = l.split()
        if int(f[2]) > int(s) and int(f[1]) < int(e): u.append((f[0], int(f[1]), int(f[2]), "MHC_CDS")); u.append((f[0], int(f[1]), int(f[2]), "gene_cds:" + f[3]))
    return pd.DataFrame(u, columns=["c", "s", "e", "unit"])
rows = []
import numpy as np
def bedmask(bed, c, s, e):
    """boolean per-base mask over [s, e) of chromosome c for a BED file (pure numpy; the BED is read once)"""
    m = np.zeros(e - s, bool)
    for l in open(bed):
        f = l.split("\t", 3)
        if f[0] != c: continue
        a, b = int(f[1]), int(f[2])
        if b > s and a < e: m[max(a, s) - s:min(b, e) - s] = True
    return m
for chain, src, tgt in [("chm13v2-hs37d5", "chm13", "hs37d5"), ("cn1-hs37d5.selfbuilt", "cn1", "hs37d5"), ("chm13v2-grch38", "chm13", "grch38"), ("cn1-grch38.selfbuilt", "cn1", "grch38")]:
    for side, b, bed in (("defer_target", tgt, f"{R}/chains_full/{chain}.defer_target.bed"), ("commit_source", src, f"{R}/chains_full/{chain}.commit_source.bed")):
        u = units(b); c, s, e = u.c.iloc[0], int(u.s.min()), int(u.e.max())
        bm = bedmask(bed, c, s, e)
        for unit, d in u.groupby("unit", sort=False):
            um = np.zeros(e - s, bool)
            for r in d.itertuples(): um[r.s - s:r.e - s] = True
            tot, ov = int(um.sum()), int((um & bm).sum())
            rows.append(dict(chain=chain, lift=f"{src}_to_{tgt}", bed=side, bed_coordinate_build=b, unit=unit, unit_bp=tot, bp_in_bed=ov, frac_in_bed=round(ov / tot, 4) if tot else None))
pd.DataFrame(rows).to_csv(f"{out}/mhc_lift_bed_overlap.tsv", sep="\t", index=False)
g = []
for b in ("hs37d5", "grch38", "chm13", "cn1"):
    t = pd.read_csv(f"annot/{b}.genes.tsv", sep="\t").set_index("gene")
    for x in REQ:
        if x in t.index: r = t.loc[x]; g.append(dict(build=b, gene=x, present_in_annotation=1, chrom=r.chrom, cds_span_start0=r.body_start, cds_span_end=r.body_end, merged_cds_bp=r.cds_bp, model_source=r.model_source))
        else: g.append(dict(build=b, gene=x, present_in_annotation=0, chrom=None, cds_span_start0=None, cds_span_end=None, merged_cds_bp=0, model_source="absent"))
pd.DataFrame(g).to_csv(f"{out}/mhc_reference_gene_content.tsv", sep="\t", index=False)
h = pd.read_csv("annot/paralog/mrna_hits.tsv", sep="\t", header=None, names=["build", "refseq_mrna", "mrna_len", "q_start", "q_end", "strand", "t_start0", "t_end", "matches", "block_len", "NM", "aln_type", "mapq"])
nm = {"NM_002124.4": "HLA-DRB1", "NM_022555.4": "HLA-DRB3", "NM_021983.5": "HLA-DRB4", "NM_002125.4": "HLA-DRB5", "NM_007293.3": "C4A", "NM_001002029.4": "C4B"}
h.insert(2, "mrna_gene", h.refseq_mrna.map(nm)); h["query_cov"] = ((h.q_end - h.q_start) / h.mrna_len).round(4); h["block_identity"] = (h.matches / h.block_len).round(4)
h["aln_type"] = h.aln_type.map({"P": "primary", "S": "secondary"})
h[h.query_cov >= 0.5].drop(columns=["q_start", "q_end"]).to_csv(f"{out}/mhc_drb_c4_paralogue_evidence.tsv", sep="\t", index=False)
o = pd.DataFrame(rows); print(o[o.unit.isin(["MHC", "MHC_CDS", "classI", "classIII", "classII"])].to_string())
print(o[(o.bed == "defer_target") & o.unit.isin(["gene_cds:" + x for x in REQ])].pivot(index="unit", columns="lift", values="frac_in_bed").to_string())
print(o[(o.bed == "commit_source") & o.unit.isin(["gene_cds:" + x for x in REQ])].pivot(index="unit", columns="lift", values="frac_in_bed").to_string())
