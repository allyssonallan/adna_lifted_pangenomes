#!/usr/bin/env python3
"""MHC track, step 4: read-level tracking by read name across arms.
For every ordered pair (source arm S, other arm O) of a comparison, each confident deduplicated MHC read of S (primary, MAPQ>=25,
samtools markdup survivor, overlapping the MHC interval) is looked up by name in O (window table from step 1, else genome-wide scan
from step 2) and its fate classified:
  same_locus            O confident in MHC, same build, |start difference| <= 10 bp
  same_gene             O confident in MHC at the same gene name (cross-build pairs; or same build shifted > 10 bp)
  both_intergenic_MHC   cross-build only: both confident in the MHC outside any annotated gene (locus identity not testable by name)
  different_MHC_gene    O confident in MHC at another gene / intergenic (other_gene given)
  conf_flank_1Mb        O confident within 1 Mb outside the MHC interval
  conf_chr6_elsewhere / conf_other_chromosome / conf_decoy_unplaced_MT   O confident elsewhere
  lowMAPQ_in_MHC / lowMAPQ_outside_MHC   O MAPQ < 25
  unmapped              O unmapped
Each output row also carries the summed aligned bases / non-damage mismatches / damage-type mismatches / indel events of those reads
as aligned in the SOURCE arm (so gained and lost reads can be compared with retained reads).
Usage: mhc_04_read_moves.py <stage1_dir> <scan_dir> <out_dir> <workers>"""
import os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
s1, sc, out, nw = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); os.makedirs(out, exist_ok=True)
ARMS = ["hs37d5", "grch38", "chm13", "cn1", "chm13_to_hs37d5", "cn1_to_hs37d5", "chm13_to_grch38", "cn1_to_grch38"]
BUILD = {"hs37d5": "hs37d5", "grch38": "grch38", "chm13": "chm13", "cn1": "cn1", "chm13_to_hs37d5": "hs37d5", "cn1_to_hs37d5": "hs37d5",
         "chm13_to_grch38": "grch38", "cn1_to_grch38": "grch38"}
CHR6 = {"hs37d5": "6", "grch38": "chr6", "chm13": "chr6", "cn1": "chr6"}
COMP = [("chm13_to_hs37d5", "hs37d5"), ("cn1_to_hs37d5", "hs37d5"), ("chm13_to_grch38", "grch38"), ("cn1_to_grch38", "grch38"), ("cn1", "chm13"),
        ("chm13", "hs37d5"), ("cn1", "hs37d5"), ("chm13", "grch38"), ("cn1", "grch38"),
        ("chm13_to_hs37d5", "chm13"), ("cn1_to_hs37d5", "cn1"), ("chm13_to_grch38", "chm13"), ("cn1_to_grch38", "cn1"),
        ("cn1_to_hs37d5", "chm13_to_hs37d5"), ("cn1_to_grch38", "chm13_to_grch38")]
PRIM = {str(i) for i in range(1, 23)} | {"X", "Y"}; PRIM |= {"chr" + c for c in PRIM}
def one(lib):
    win = {a: pd.read_parquet(f"{s1}/{lib}/{a}.reads.parquet", columns=["name", "start", "mapq", "kept", "in_mhc", "gene", "feature", "aligned", "mm_other", "mm_deam", "indel_ev"]) for a in ARMS}
    U = set()
    for d in win.values(): U.update(d.name[(d.mapq >= 25) & d.in_mhc].values)
    status = {}; qc = []
    for a in ARMS:
        d = win[a]; d = d[d.name.isin(U)].copy()
        d["gene"] = np.where(d.feature.astype(str) == "intergenic", "intergenic", d.gene.astype(str))
        conf = d.mapq >= 25
        d["cat"] = np.select([conf & d.in_mhc, conf & ~d.in_mhc, ~conf & d.in_mhc], ["conf_MHC", "conf_flank_1Mb", "lowMAPQ_in_MHC"], "lowMAPQ_outside_MHC")
        d = d[["name", "cat", "gene", "start", "feature"]]
        f = f"{sc}/{lib}/{a}.scan.tsv"
        if os.path.getsize(f):
            s = pd.read_csv(f, sep="\t", header=None, names=["name", "flag", "chrom", "pos", "mapq", "cigar"], dtype={"chrom": str}, quoting=3)
            um = (s.flag & 4) > 0
            s["cat"] = np.select([um, s.mapq < 25, s.chrom == CHR6[BUILD[a]], s.chrom.isin(PRIM)],
                                 ["unmapped", "lowMAPQ_outside_MHC", "conf_chr6_elsewhere", "conf_other_chromosome"], "conf_decoy_unplaced_MT")
            s["gene"] = np.where(um, "*", s.chrom); s["start"] = s.pos - 1; s["feature"] = "outside"
            d = pd.concat([d.astype({"feature": str}), s[["name", "cat", "gene", "start", "feature"]]], ignore_index=True)
        nreq = sum(1 for _ in open(f"{sc}/{lib}/{a}.names"))
        qc.append(dict(library=lib, arm=a, names_in_U=len(U), found_in_window=int(len(d) - (os.path.getsize(f) > 0 and len(s))), scan_requested=nreq,
                       scan_found=int(os.path.getsize(f) > 0 and len(s)), duplicated_names=int(d.name.duplicated().sum()), missing=len(U) - d.name.nunique()))
        status[a] = d.drop_duplicates("name").set_index("name")
    rows = []
    for X, D in COMP:
        same_build = BUILD[X] == BUILD[D]
        for S, O in ((X, D), (D, X)):
            src = win[S]; src = src[src.kept & src.in_mhc]
            g = np.where(src.feature.astype(str) == "intergenic", "intergenic", src.gene.astype(str))
            o = status[O].reindex(src.name.values)
            ocat = o.cat.fillna("not_found").values; ogene = o.gene.fillna("NA").values.astype(str)
            samegene = (ocat == "conf_MHC") & (ogene == g)
            if same_build:
                sameloc = (ocat == "conf_MHC") & (np.abs(o.start.values - src.start.values) <= 10)
                fate = np.select([sameloc, samegene & (g != "intergenic"), ocat == "conf_MHC"], ["same_locus", "same_gene", "different_MHC_gene"], ocat)
            else:
                fate = np.select([samegene & (g != "intergenic"), samegene, ocat == "conf_MHC"], ["same_gene", "both_intergenic_MHC", "different_MHC_gene"], ocat)
            og = np.where(np.isin(fate, ["same_locus", "same_gene", "both_intergenic_MHC", "lowMAPQ_outside_MHC", "unmapped", "conf_flank_1Mb", "not_found"]), "", ogene)
            t = pd.DataFrame({"gene": g, "on_cds": (src.feature.astype(str) == "cds").values, "fate": fate, "other_gene": og})
            t["aligned_bases"] = src.aligned.values.astype(np.int64); t["mm_other"] = src.mm_other.values.astype(np.int64)
            t["mm_deam"] = src.mm_deam.values.astype(np.int64); t["indel_events"] = src.indel_ev.values.astype(np.int64); t["n_reads"] = 1
            t = t.groupby(["gene", "on_cds", "fate", "other_gene"])[["n_reads", "aligned_bases", "mm_other", "mm_deam", "indel_events"]].sum().reset_index()
            t.insert(0, "library", lib); t.insert(1, "comparison", f"{X}_vs_{D}"); t.insert(2, "source_arm", S); t.insert(3, "other_arm", O)
            rows.append(t)
    return pd.concat(rows, ignore_index=True), pd.DataFrame(qc)
if __name__ == "__main__":
    libs = sorted(d for d in os.listdir(s1) if os.path.isdir(f"{s1}/{d}") and d != "win")
    with Pool(nw) as p: res = p.map(one, libs, chunksize=1)
    mv = pd.concat([r[0] for r in res], ignore_index=True); qc = pd.concat([r[1] for r in res], ignore_index=True)
    qc.to_csv(f"{out}/read_lookup_qc.tsv", sep="\t", index=False)
    mv.to_parquet(f"{out}/read_moves_by_library.parquet", index=False)
    print(qc[["scan_requested", "scan_found", "duplicated_names", "missing"]].sum().to_string())
