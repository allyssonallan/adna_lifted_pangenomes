#!/usr/bin/env python3
"""Classify pooled new-region loci (11_new_regions.py pool output) by sequence class and by what GRC does with the
same reads, and list gene loci that are genuinely gained.

A locus is 'gained vs X' when < 50% of its deduplicated MAPQ>=25 T2T reads are placed at MAPQ>=25 by the direct
bwa-aln mapping to X (hs37d5 or GRCh38 no-alt). Loci whose reads ARE confidently placed in X are not new sequence
for practical purposes (region-definition artefacts such as PAR1, or a paralogue / the hs37d5 decoy absorbing them);
'decoy' marks loci whose reads go to the hs37d5 decoy contig.
Outputs (results/newregions/):
  <ref>_loci.classified.tsv          all loci with class + gained flags
  <ref>_class_summary.tsv            class x gained summary (loci, reads, damage, samples)
  <ref>_gained_gene_loci.tsv         gene/CDS loci gained vs hs37d5 or GRCh38 with >= 20 dedup reads in >= 3 samples
  cn1_specific_loci.tsv              CN1 loci in CN1 sequence absent from CHM13 with >= 20 dedup reads in >= 3 samples
Usage: 14_newregion_summary.py <newregions_dir>
"""
import re, sys
import pandas as pd

D = sys.argv[1]


def seq_class(r):
    c = str(r.get("censat")) if pd.notna(r.get("censat")) else ""
    if c:
        return "censat:" + re.split(r"[_(]", c.split(";")[0])[0]
    if pd.notna(r.get("exon")):
        return "CDS"
    if pd.notna(r.get("gene")):
        return "gene (non-CDS)"
    if pd.notna(r.get("segdup")):
        return "segdup"
    return "other"


for ref in ("chm13", "cn1"):
    L = pd.read_csv(f"{D}/{ref}_newregion_loci.tsv", sep="\t")
    L["seq_class"] = L.apply(seq_class, axis=1)
    L["gained_vs_hs37d5"] = (L.pct_conf_in_hs37d5 < 0.5).astype(int)
    L["gained_vs_grch38"] = (L.pct_conf_in_grch38 < 0.5).astype(int)
    L["hs37d5_decoy"] = (L.top_hs37d5_contig == "hs37d5").astype(int)
    L["status"] = [("gained_both" if a and b else "gained_hs37d5_only" if a else "gained_grch38_only" if b else
                    "placed_in_GRC_decoy" if d else "placed_in_GRC_chromosome")
                   for a, b, d in zip(L.gained_vs_hs37d5, L.gained_vs_grch38, L.hs37d5_decoy)]
    L.to_csv(f"{D}/{ref}_loci.classified.tsv", sep="\t", index=False)
    S = L.groupby(["seq_class", "status"]).agg(loci=("locus", "size"), dedup_reads=("dedup_reads", "sum"),
                                                Mb=("length_bp", lambda x: round(x.sum() / 1e6, 3)),
                                                mean_samples=("samples", "mean"), c5_CtoT=("c5_CtoT", "mean"),
                                                g3_GtoA=("g3_GtoA", "mean"), mean_len=("mean_len", "mean")).reset_index()
    S.round(4).to_csv(f"{D}/{ref}_class_summary.tsv", sep="\t", index=False)
    G = L[L.seq_class.isin(["CDS", "gene (non-CDS)"]) & ((L.gained_vs_hs37d5 == 1) | (L.gained_vs_grch38 == 1))
          & (L.dedup_reads >= 20) & (L.samples >= 3)].copy()
    G["genes"] = G.exon.fillna(G.gene).str.replace(r"\|[^;]*", "", regex=True)
    keep = ["chrom", "start", "end", "length_bp", "genes", "seq_class", "status", "dedup_reads", "samples",
            "pct_conf_in_hs37d5", "pct_conf_in_grch38", "top_hs37d5_contig", "c5_CtoT", "g3_GtoA", "mean_len"]
    keep += [c for c in ("segdup", "sr_accessible_mask", "hs1only_sr_accessible") if c in G]
    G.sort_values("dedup_reads", ascending=False)[keep].to_csv(f"{D}/{ref}_gained_gene_loci.tsv", sep="\t", index=False)
    tot = S.groupby("status").dedup_reads.sum()
    print(f"== {ref}: {len(L)} loci, {int(L.dedup_reads.sum())} dedup reads; by status:", tot.to_dict())
    print(f"   gained gene loci (>=20 reads, >=3 samples): {len(G)}")
    if ref == "cn1" and "absent_CHM13_chain" in L:
        C = L[(L.absent_CHM13_chain == 1) & (L.dedup_reads >= 20) & (L.samples >= 3)].copy()
        C["genes"] = C.exon.fillna(C.gene).fillna("").str.replace(r"\|[^;]*", "", regex=True)
        C.sort_values("dedup_reads", ascending=False)[
            ["chrom", "start", "end", "length_bp", "genes", "seq_class", "status", "dedup_reads", "samples",
             "pct_conf_in_hs37d5", "pct_conf_in_grch38", "c5_CtoT", "g3_GtoA"]].to_csv(f"{D}/cn1_specific_loci.tsv", sep="\t", index=False)
        print(f"   CN1-specific (absent from CHM13) loci (>=20 reads, >=3 samples): {len(C)}, "
              f"{int(C.dedup_reads.sum())} reads; with genes: {int((C.genes != '').sum())}")
