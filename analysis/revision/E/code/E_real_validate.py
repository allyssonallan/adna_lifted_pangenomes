#!/usr/bin/env python3
"""Validate the array route of the re-run lifts (E_real_lift.sh + E_real_extract.py + E_join_lift.py final-record rule)
against the original review-check arrays of the same arm (cn1_to_hs37d5, project chain and defer BED).
Final confident set of the re-run = committed records with MAPQ>=25 on chr1-22/X/Y, plus deferred reads whose
direct-target record has MAPQ>=25 (direct record taken). Compared read by read (blake2b-64 name hash) with the
original -final.bam arrays. Usage: E_real_validate.py <out.tsv> <lib> [lib ...]"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/home/test1/adna_clinical/revision_tracks/E/scripts")
import E_join_lift as J
rows = []
for S in sys.argv[2:]:
    T = J.srt(J.load(S, "hs37d5", ("h", "mq", "ch", "p5", "st"))); T["mq"] = T["mq"].astype(np.int16)
    z = np.load(f"{J.E}/real/arr/{S}.cn1std_to_hs37d5.npz")
    comm = {k: z[k] for k in ("h", "mq", "ch", "p5", "st")}
    dh = np.unique(z["deferred"]); mqd, hit = J.lookup(T["h"], T["mq"], dh); keep = hit & (mqd >= 25)
    i = np.searchsorted(T["h"], dh[keep]); dfr = {k: T[k][i] for k in ("h", "mq", "ch", "p5", "st")}
    N = J.srt({k: np.concatenate([comm[k], dfr[k]]) for k in comm})
    O = J.srt(J.load(S, "cn1_to_hs37d5", ("h", "mq", "ch", "p5", "st")))
    common, iN, iO = np.intersect1d(N["h"], O["h"], return_indices=True)
    same_pos = (N["ch"][iN] == O["ch"][iO]) & (N["p5"][iN] == O["p5"][iO]) & (N["st"][iN] == O["st"][iO])
    rows.append(dict(sample=S, rerun_conf=len(N["h"]), original_conf=len(O["h"]), common=len(common),
                     rerun_only=len(N["h"]) - len(common), original_only=len(O["h"]) - len(common),
                     common_same_position=int(same_pos.sum()), common_same_mapq=int((N["mq"][iN].astype(int) == O["mq"][iO].astype(int)).sum()),
                     committed_conf=len(comm["h"]), deferred=len(dh), deferred_taken_from_direct=int(keep.sum()),
                     dup_hash_rerun=len(N["h"]) - len(np.unique(N["h"]))))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[1], sep="\t", index=False)
