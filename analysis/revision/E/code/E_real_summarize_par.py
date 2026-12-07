#!/usr/bin/env python3
"""Per-library T38-style decomposition for the re-run arms (E_join_lift.py), next to the original arms, and pooled sums
over the libraries that have every requested arm. Aggregate counts only (read counts per library and arm).
Parallel over libraries (NPROC, default 12); same rows and order as the serial version.
Output: E/cn1_real_lift_decomposition_by_library.tsv, E/cn1_real_lift_decomposition_pooled.tsv"""
import os, sys, pandas as pd, numpy as np
sys.path.insert(0, "/home/test1/adna_clinical/revision_tracks/E/scripts")
import E_join_lift as J
E = J.E; F = "/home/test1/adna_clinical/leviosam2_experiments/full/bams"
LIBS = sorted(s for s in os.listdir(F) if s not in ("Brazil2", "Brazil12"))
ARMS = [("cn1off_to_grch38", "grch38", "cn1_to_grch38"), ("cn1d_to_hs37d5", "hs37d5", "cn1_to_hs37d5"), ("cn1d_to_grch38", "grch38", "cn1_to_grch38")]
def one(S):
    specs = ["ORIG:hs37d5:cn1:cn1_to_hs37d5", "ORIG:grch38:cn1:cn1_to_grch38"]
    specs += [f"{a}:{t}:cn1:{o}" for a, t, o in ARMS if os.path.exists(f"{E}/real/arr/{S}.{a}.npz")]
    if os.path.exists(f"{E}/real/arr/{S}.cn1std_to_hs37d5.npz"): specs.append("cn1std_to_hs37d5:hs37d5:cn1:cn1_to_hs37d5")
    r = J.main(S, specs); print(S, len(specs), flush=True); return r
from multiprocessing import Pool
with Pool(int(os.environ.get("NPROC", "12"))) as pool:
    rows = [x for r in pool.map(one, LIBS, chunksize=1) for x in r]   # map keeps LIBS order, so output equals the serial run
D = pd.DataFrame(rows); D.to_csv(f"{E}/cn1_real_lift_decomposition_by_library.tsv", sep="\t", index=False)
num = [c for c in D.columns if c not in ("sample", "arm", "target") and D[c].dtype != object]
P = []
for a, t, o in ARMS + [("cn1std_to_hs37d5", "hs37d5", "cn1_to_hs37d5")]:
    have = sorted(D.loc[D.arm == a, "sample"])
    if not have: continue
    for lab in (a, o + "(original)"):
        d = D[(D.arm == lab) & D["sample"].isin(have)]
        r = d[num].sum(numeric_only=True).to_dict(); r.update(arm=lab, compared_with=a, target=t, n_libraries=len(have),
            libraries_net_gt0=int((d.net > 0).sum()), libraries_netsym_gt0=int((d.net_sym > 0).sum()))
        r["pct_only_lifted_amb_all3"] = round(100 * r["only_lifted_amb_all3"] / r["only_lifted"], 2) if r["only_lifted"] else None
        r["pct_only_direct_amb_others"] = round(100 * r["only_direct_amb_others"] / r["only_direct"], 2) if r["only_direct"] else None
        P.append(r)
P = pd.DataFrame(P); first = ["arm", "compared_with", "target", "n_libraries"]
P = P[first + [c for c in P.columns if c not in first]]
for c in ("n_deferred", "committed", "committed_unliftable_unmapped"):
    if c in P: P.loc[P.arm.str.endswith("(original)"), c] = np.nan
P.to_csv(f"{E}/cn1_real_lift_decomposition_pooled.tsv", sep="\t", index=False); print(P.T.to_string())
