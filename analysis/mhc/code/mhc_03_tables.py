#!/usr/bin/env python3
"""MHC track, step 3: assemble mhc_region_by_arm.tsv, mhc_gene_by_arm.tsv, mhc_mismatch_by_arm.tsv from the step-1 outputs.
Usage: mhc_03_tables.py <stage1_dir> <out_dir>"""
import os, sys
import numpy as np, pandas as pd
s1, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
ARMS = ["hs37d5", "grch38", "chm13", "cn1", "chm13_to_hs37d5", "cn1_to_hs37d5", "chm13_to_grch38", "cn1_to_grch38"]
libs = sorted(d for d in os.listdir(s1) if os.path.isdir(f"{s1}/{d}") and d != "win")
SENS = {"Brazil2", "Brazil12"}
def meta(d):
    d.insert(1, "library_set", np.where(d.library.isin(SENS), "sensitivity_10pct_subsample", "primary"))
    d.insert(3, "arm_type", np.where(d.arm.str.contains("_to_"), "lifted", "direct"))
    return d
reg = meta(pd.concat([pd.read_csv(f"{s1}/{l}/{a}.region.tsv", sep="\t") for l in libs for a in ARMS], ignore_index=True))
reg["frac_reads_mapq_lt25_raw"] = reg.reads_mapq_lt25_raw / reg.reads_mapped_raw
reg["frac_bases_ge1x"] = reg.bases_ge1x / reg.region_bp; reg["frac_bases_ge3x"] = reg.bases_ge3x / reg.region_bp
reg["duplicate_fraction_conf"] = 1 - reg.reads_conf_dedup / reg.reads_conf_raw
keep = ["library", "library_set", "arm", "arm_type", "build", "region", "region_bp", "reads_mapped_raw", "reads_mapq_lt25_raw", "reads_mapq0_raw",
        "frac_reads_mapq_lt25_raw", "reads_conf_raw", "reads_conf_dedup", "duplicate_fraction_conf", "bases_ge1x", "bases_ge3x", "frac_bases_ge1x",
        "frac_bases_ge3x", "mean_depth"]
reg[keep].to_csv(f"{out}/mhc_region_by_arm.tsv", sep="\t", index=False, float_format="%.6g")
gene = meta(pd.concat([pd.read_csv(f"{s1}/{l}/{a}.gene.tsv", sep="\t") for l in libs for a in ARMS], ignore_index=True))
gene["frac_reads_mapq_lt25_raw"] = gene.reads_mapq_lt25_raw / gene.reads_mapped_raw.where(gene.reads_mapped_raw > 0)
gene = gene.rename(columns={"region_bp": "feature_bp"})
gene["frac_bases_ge1x"] = gene.bases_ge1x / gene.feature_bp
gk = ["library", "library_set", "arm", "arm_type", "build", "gene", "biotype", "feature", "model_source", "feature_bp", "reads_mapped_raw", "reads_mapq_lt25_raw",
      "reads_mapq0_raw", "frac_reads_mapq_lt25_raw", "reads_conf_raw", "reads_conf_dedup", "bases_ge1x", "bases_ge3x", "frac_bases_ge1x", "mean_depth",
      "aligned_bases", "mm_other", "mm_deam", "indel_events"]
gene[gk].to_csv(f"{out}/mhc_gene_by_arm.tsv", sep="\t", index=False, float_format="%.6g")
# ---- mismatch: (1) all confident deduplicated reads, per aligned base inside the region (position-based) ----
mm = reg[["library", "library_set", "arm", "arm_type", "build", "region", "reads_conf_dedup", "aligned_bases", "mm_other", "mm_deam", "indel_events"]].rename(columns={"reads_conf_dedup": "n_reads"})
mm.insert(6, "readset", "all_confident_dedup")
# ---- (2) shared reads: deduplicated confident MHC reads of the direct hs37d5 arm that are confident (MAPQ>=25) in the MHC in all 8 arms ----
rows = []
for l in libs:
    d = {a: pd.read_parquet(f"{s1}/{l}/{a}.reads.parquet", columns=["name", "mapq", "in_mhc", "kept", "aligned", "mm_other", "mm_deam", "indel_ev", "subregion", "feature"]) for a in ARMS}
    anc = d["hs37d5"]; anc = anc[anc.kept & anc.in_mhc].set_index("name")
    shared = anc.index
    sub = {}
    for a in ARMS:
        x = d[a]; x = x[(x.mapq >= 25) & x.in_mhc].drop_duplicates("name").set_index("name"); sub[a] = x
        shared = shared.intersection(x.index)
    lab = anc.loc[shared, ["subregion", "feature"]]
    sets = {"MHC": shared, "MHC_CDS": lab.index[lab.feature == "cds"]}
    for c in ("classI", "classIII", "classII"):
        sets[c] = lab.index[lab.subregion == c]; sets[c + "_CDS"] = lab.index[(lab.subregion == c) & (lab.feature == "cds")]
    for a in ARMS:
        for r, idx in sets.items():
            x = sub[a].loc[idx]
            rows.append(dict(library=l, arm=a, region=r, readset="shared_reads_confident_in_all_8_arms", n_reads=len(x), aligned_bases=int(x.aligned.sum()),
                             mm_other=int(x.mm_other.sum()), mm_deam=int(x.mm_deam.sum()), indel_events=int(x.indel_ev.sum())))
    print(l, "shared", len(shared), "of", len(anc), flush=True)
sh = meta(pd.DataFrame(rows)); sh["build"] = sh.arm.map(reg.drop_duplicates("arm").set_index("arm").build)
mm = pd.concat([mm, sh[mm.columns]], ignore_index=True)
for k in ("mm_other", "mm_deam"): mm[f"{k}_per_aligned_base"] = mm[k] / mm.aligned_bases.where(mm.aligned_bases > 0)
mm["indel_events_per_aligned_base"] = mm.indel_events / mm.aligned_bases.where(mm.aligned_bases > 0)
mm.to_csv(f"{out}/mhc_mismatch_by_arm.tsv", sep="\t", index=False, float_format="%.6g")
print(reg.shape, gene.shape, mm.shape)
