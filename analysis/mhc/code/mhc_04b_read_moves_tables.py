#!/usr/bin/env python3
"""MHC track, step 4b: pooled read-move tables from moves/read_moves_by_library.parquet.
 mhc_read_moves.tsv               tidy: comparison x direction x library_set x gene x fate x other_gene -> n_reads (pooled), n_libraries
 mhc_read_moves_gene_summary.tsv  per comparison x library_set x gene: reads in arm / baseline, retained, gains and losses by fate class, net
 mhc_read_moves_by_library.tsv    per comparison x library (whole MHC): gains / losses by fate class (consistency across libraries)
'gain'  = confident deduplicated MHC read of the ARM that the BASELINE does not place confidently at the same locus / gene.
'loss'  = confident deduplicated MHC read of the BASELINE that the ARM does not place confidently at the same locus / gene.
Usage: mhc_04b_read_moves_tables.py <moves_dir> <tables_dir>"""
import sys
import numpy as np, pandas as pd
mvd, T = sys.argv[1], sys.argv[2]
m = pd.read_parquet(f"{mvd}/read_moves_by_library.parquet")
m["arm"] = m.comparison.str.split("_vs_").str[0]; m["baseline"] = m.comparison.str.split("_vs_").str[1]
RET = ["same_locus", "same_gene", "both_intergenic_MHC"]
m["retained"] = m.fate.isin(RET)
m["direction"] = np.where(m.source_arm == m.arm, np.where(m.retained, "retained_arm_view", "gain_in_arm"), np.where(m.retained, "retained_baseline_view", "loss_from_baseline"))
m["library_set"] = np.where(m.library.isin(["Brazil2", "Brazil12"]), "sensitivity_Brazil2_Brazil12_10pct", "primary24")
m["fate_class"] = m.fate.map({"same_locus": "retained", "same_gene": "retained", "both_intergenic_MHC": "retained", "different_MHC_gene": "other_MHC_gene_or_intergenic",
                              "lowMAPQ_in_MHC": "lowMAPQ", "lowMAPQ_outside_MHC": "lowMAPQ", "unmapped": "unmapped", "conf_flank_1Mb": "outside_MHC",
                              "conf_chr6_elsewhere": "outside_MHC", "conf_other_chromosome": "outside_MHC", "conf_decoy_unplaced_MT": "outside_MHC"})
m["n_cds"] = m.n_reads * m.on_cds
key = ["comparison", "arm", "baseline", "direction", "source_arm", "other_arm", "library_set", "gene", "fate", "other_gene"]
t = m.groupby(key).agg(n_reads=("n_reads", "sum"), n_reads_on_cds=("n_cds", "sum"), n_libraries=("library", "nunique"), aligned_bases_in_source_arm=("aligned_bases", "sum"),
                       mm_other_in_source_arm=("mm_other", "sum"), mm_deam_in_source_arm=("mm_deam", "sum"), indel_events_in_source_arm=("indel_events", "sum")).reset_index()
t = t.rename(columns={"gene": "gene_in_source_arm", "fate": "fate_in_other_arm", "other_gene": "gene_or_contig_in_other_arm"})
t.to_csv(f"{T}/mhc_read_moves.tsv", sep="\t", index=False)
# ---- gene summary ----
def summarise(d, by):
    src_arm = d[d.source_arm == d.arm]; src_base = d[d.source_arm == d.baseline]
    o = pd.DataFrame({"n_reads_arm": src_arm.groupby(by).n_reads.sum(), "n_reads_baseline": src_base.groupby(by).n_reads.sum(),
                      "retained_arm_view": src_arm[src_arm.retained].groupby(by).n_reads.sum(), "retained_baseline_view": src_base[src_base.retained].groupby(by).n_reads.sum()})
    for lab, s in (("gain", src_arm), ("loss", src_base)):
        s = s[~s.retained]
        o[f"{lab}_total"] = s.groupby(by).n_reads.sum()
        for fc, nm in (("unmapped", "unmapped"), ("lowMAPQ", "lowMAPQ"), ("other_MHC_gene_or_intergenic", "other_MHC_gene"), ("outside_MHC", "outside_MHC")):
            o[f"{lab}_{'from' if lab == 'gain' else 'to'}_{nm}"] = s[s.fate_class == fc].groupby(by).n_reads.sum()
    o = o.fillna(0).astype(int); o["net_arm_minus_baseline"] = o.n_reads_arm - o.n_reads_baseline
    return o
g = summarise(m, ["comparison", "arm", "baseline", "library_set", "gene"])
pl = summarise(m, ["comparison", "library_set", "gene", "library"])["net_arm_minus_baseline"].reset_index()
cnt = pl.groupby(["comparison", "library_set", "gene"]).net_arm_minus_baseline.agg(n_libraries_net_positive=lambda s: int((s > 0).sum()), n_libraries_net_negative=lambda s: int((s < 0).sum()))
g = g.reset_index().merge(cnt.reset_index(), on=["comparison", "library_set", "gene"], how="left")
g.to_csv(f"{T}/mhc_read_moves_gene_summary.tsv", sep="\t", index=False)
bl = summarise(m, ["comparison", "arm", "baseline", "library_set", "library"]).reset_index()
bl.to_csv(f"{T}/mhc_read_moves_by_library.tsv", sep="\t", index=False)
# ---- mismatch quality of retained / gained / lost reads (pooled; rates per aligned base in the source arm) ----
q = m.groupby(["comparison", "arm", "baseline", "library_set", "direction", "source_arm", "fate_class"])[["n_reads", "aligned_bases", "mm_other", "mm_deam", "indel_events"]].sum().reset_index()
q["mm_other_per_aligned_base"] = q.mm_other / q.aligned_bases; q["mm_deam_per_aligned_base"] = q.mm_deam / q.aligned_bases; q["indel_events_per_aligned_base"] = q.indel_events / q.aligned_bases
q = q.rename(columns={"fate_class": "fate_class_in_other_arm"})
q.to_csv(f"{T}/mhc_read_moves_quality.tsv", sep="\t", index=False, float_format="%.6g")
print(t.shape, g.shape, bl.shape, q.shape)
