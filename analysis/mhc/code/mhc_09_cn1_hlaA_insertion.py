#!/usr/bin/env python3
"""MHC track, step 9: fate on native CN1 of the reads that direct GRCh38 places confidently (deduplicated) at HLA-A, with respect to the
65,744-bp CN1 insertion chr6:30,027,330-30,093,074 (commit-source BED; absent from GRC) that carries an HLA-A-like copy at
chr6:30,051,666-30,055,460 (mhc_00e). Pooled over the 24 primary libraries.  Usage: mhc_09_cn1_hlaA_insertion.py <stage1_dir> <out_tsv>"""
import os, sys, collections
import pandas as pd
s1, out = sys.argv[1], sys.argv[2]
INS = (30027330, 30093074); COPY = (30051666 - 500, 30055460 + 500)
c = collections.Counter(); nl = collections.defaultdict(set)
libs = sorted(d for d in os.listdir(s1) if os.path.isdir(f"{s1}/{d}") and d not in ("win", "Brazil2", "Brazil12"))
for lib in libs:
    a = pd.read_parquet(f"{s1}/{lib}/grch38.reads.parquet", columns=["name", "kept", "in_mhc", "gene"]); a = a[a.kept & a.in_mhc & (a.gene == "HLA-A")]
    b = pd.read_parquet(f"{s1}/{lib}/cn1.reads.parquet", columns=["name", "start", "end", "mapq", "gene"]).drop_duplicates("name").set_index("name")
    j = a.drop(columns="gene").join(b, on="name", how="left")
    for r in j.itertuples():
        if pd.isna(r.start): k = "not_in_CN1_MHC_window(unmapped_or_elsewhere)"
        else:
            where = "HLA-A-like_copy_in_insertion" if (r.end > COPY[0] and r.start < COPY[1]) else ("insertion_other" if (r.end > INS[0] and r.start < INS[1]) else ("CN1_HLA-A" if r.gene == "HLA-A" else "other_CN1_MHC_locus"))
            k = ("confident_" if r.mapq >= 25 else "MAPQlt25_") + where
        c[k] += 1; nl[k].add(lib)
tot = sum(c.values())
pd.DataFrame([dict(fate_on_native_CN1=k, n_reads=v, fraction=round(v / tot, 4), n_libraries=len(nl[k])) for k, v in c.most_common()]).to_csv(out, sep="\t", index=False)
print(open(out).read())
