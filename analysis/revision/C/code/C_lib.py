"""Shared per-read machinery for track C (simulated reads with known origin).

Scoring rule = analysis/simulation/sim/06_score_mapping.py (levioSAM2 Methods 4.4): a read is CORRECT if its primary
record is aligned to the true contig with POS (first un-clipped base) within 10 bp of the leftmost base of the true
interval; INCORRECT if aligned elsewhere; UNALIGNED otherwise. Strata = any overlap (>=1 bp) of the true hs37d5
interval with the stratum BED (same BEDs and the same bedtools call as 06_score_mapping.py). T10-style "gained"
numbers = n_correct(arm) - n_correct(direct) and n_incorrect(arm) - n_incorrect(direct) at MAPQ>=25, genome-wide
read set ("gw"), all read lengths.
"""
import os, re, subprocess, multiprocessing as mp
import numpy as np, pandas as pd, pysam

C = "/home/test1/adna_clinical/revision_tracks/C"
W = "/home/test1/adna_clinical/revision_tracks/_inputs/ws/1dd3727b-4999-4182-be20-08b75bb47c76"
PACK = f"{W}/packdir/pack"
FQ = f"{W}/s1/garg/fastq"
PROFILES = {"simL_user": ("Lindo300", "user", "user.damaged"),
            "simE_untreated": ("Enoque65", "untreated", "untreated.damaged"),
            "simL_none": ("Lindo300", "none", "user.none")}
TOL = 10
MDRE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
CACHE = f"{C}/sim/cache"; os.makedirs(CACHE, exist_ok=True)


def truth(S):
    p = PROFILES[S][2]
    f = f"{CACHE}/truth.{S}.pkl"
    if os.path.exists(f): return pd.read_pickle(f)
    tr = pd.read_csv(f"{FQ}/sim.{p}.truth.tsv.gz", sep="\t", dtype={"contig": str})
    tr["idx"] = np.arange(len(tr))
    t38 = pd.read_csv(f"{C}/sim/truth/truth38.{p}.tsv", sep="\t", dtype={"contig38": str}).set_index("idx").reindex(np.arange(len(tr)))
    tr["contig38"] = t38.contig38.values; tr["start38"] = t38.start38.values
    tr.to_pickle(f + ".partial"); os.replace(f + ".partial", f)
    return tr


def strata_list():
    L = [(os.path.basename(b)[:-4], f"{PACK}/hs37d5/strata/{b}") for b in sorted(os.listdir(f"{PACK}/hs37d5/strata")) if b.endswith(".bed")]
    L += [("cmrg_genes", f"{PACK}/hs37d5/cmrg_genes.bed")]
    L += [(n, f"{W}/s1/strata/{n}.bed") for n in ("liftable_from_chm13", "not_liftable_from_chm13", "liftable_from_cn1", "not_liftable_from_cn1")]
    return L


def strata(S):
    f = f"{CACHE}/strata.{S}.npz"
    if os.path.exists(f):
        z = np.load(f); return {k: z[k] for k in z.files}
    tr = truth(S); n = len(tr)
    bed = f"{CACHE}/truth.{S}.bed"
    tr[["contig", "start0", "end", "idx"]].to_csv(bed, sep="\t", header=False, index=False)
    st = {"all": np.ones(n, bool)}
    for nm, b in strata_list():
        o = subprocess.run(f"bedtools intersect -u -a {bed} -b {b} | cut -f4", shell=True, capture_output=True, text=True, check=True).stdout
        m = np.zeros(n, bool)
        if o: m[np.array(o.split(), np.int64)] = True
        st[nm] = m
    prim = set([str(i) for i in range(1, 23)] + ["X"])
    st["contig_primary_1_22_X"] = tr.contig.isin(prim).values
    st["contig_GL_unplaced"] = tr.contig.str.startswith("GL").values
    st["contig_hs37d5_decoy"] = (tr.contig == "hs37d5").values
    st["read_has_deamination"] = ((tr.n_ct + tr.n_ga) > 0).values
    st["_gw"] = (tr["set"] == "gw").values
    os.remove(bed)
    np.savez(f + ".partial.npz", **st); os.replace(f + ".partial.npz", f)
    return st


def _damage_mm(r, k):
    """number of damage-type mismatches (read-orientation C->T within k bases of the 5' end, G->A within k bases of
    the 3' end; k=None: anywhere) in one aligned record, from MD + strand."""
    seq = r.query_sequence; L = r.query_length; rev = r.is_reverse
    out = {kk: 0 for kk in k}
    for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
        if not rb.islower(): continue
        u = rb.upper(); q = seq[qp]
        ct = (u == "C" and q == "T"); ga = (u == "G" and q == "A")
        if not (ct or ga): continue
        # read orientation: forward read -> stored C>T is 5' C>T, stored G>A is 3' G>A;
        # reverse read -> stored G>A is read C>T at the 5' end (right side), stored C>T is read G>A at the 3' end (left side)
        if not rev:
            is5, off = (True, qp) if ct else (False, L - 1 - qp)
        else:
            is5, off = (True, L - 1 - qp) if ga else (False, qp)
        for kk in k:
            if kk is None or off < kk: out[kk] += 1
    return out


def _read_chunk(args):
    import array
    bam, region, n, want_dam, refmap = args
    I = array.array("q"); AL = array.array("b"); TID = array.array("i"); POS = array.array("q"); MQ = array.array("h")
    END = array.array("q"); NM = array.array("h"); REV = array.array("b"); DAM = {k: array.array("h") for k in (3, 5, None)}
    with pysam.AlignmentFile(bam, threads=2) as f:
        for r in f.fetch(region):
            if r.flag & 0x900: continue
            I.append(int(r.query_name.rsplit("_", 1)[1]))
            if r.is_unmapped:
                AL.append(0); TID.append(-1); POS.append(-1); MQ.append(0); END.append(-1); NM.append(-1); REV.append(0)
                if want_dam:
                    for k in DAM: DAM[k].append(0)
                continue
            AL.append(1); TID.append(refmap[r.reference_name]); POS.append(r.reference_start); MQ.append(r.mapping_quality)
            END.append(r.reference_end); REV.append(1 if r.is_reverse else 0)
            nm = r.get_tag("NM") if r.has_tag("NM") else -1; NM.append(nm)
            if want_dam:
                d = _damage_mm(r, (3, 5, None)) if nm > 0 else {3: 0, 5: 0, None: 0}
                for k in DAM: DAM[k].append(d[k])
    res = dict(idx=np.frombuffer(I, np.int64), al=np.frombuffer(AL, np.int8).astype(bool), tid=np.frombuffer(TID, np.int32),
               pos=np.frombuffer(POS, np.int64), mq=np.frombuffer(MQ, np.int16), end=np.frombuffer(END, np.int64),
               nm=np.frombuffer(NM, np.int16), rev=np.frombuffer(REV, np.int8).astype(bool))
    if want_dam:
        for k in DAM: res[f"dam{k}"] = np.frombuffer(DAM[k], np.int16)
    return res


def read_bam(bam, n, want_dam=False, procs=24, cache=True):
    """per-read arrays for primary records. Contig names are returned as strings in 'ctg' (object array).
    BAM must be coordinate-sorted and indexed (one fetch per contig in parallel) - unmapped reads without
    coordinates are not read (they count as unaligned, as in 06_score_mapping.py)."""
    cf = f"{CACHE}/reads.{os.path.basename(bam)}.{'dam' if want_dam else 'plain'}.npz"
    if cache and os.path.exists(cf) and os.path.getmtime(cf) > os.path.getmtime(bam):
        z = np.load(cf, allow_pickle=True); return {k: z[k] for k in z.files}
    with pysam.AlignmentFile(bam) as f:
        refs = list(f.references); idxst = f.get_index_statistics()
    refmap = {r: i for i, r in enumerate(refs)}
    regs = [s.contig for s in idxst if s.mapped > 0]
    with mp.Pool(procs) as pool:
        parts = pool.map(_read_chunk, [(bam, r, n, want_dam, refmap) for r in regs])
    out = dict(al=np.zeros(n, bool), tid=np.full(n, -1, np.int32), pos=np.full(n, -1, np.int64), mq=np.zeros(n, np.int16),
               end=np.full(n, -1, np.int64), nm=np.full(n, -1, np.int16), rev=np.zeros(n, bool))
    if want_dam:
        for k in (3, 5, None): out[f"dam{k}"] = np.zeros(n, np.int16)
    for p in parts:
        for k in out: out[k][p["idx"]] = p[k]
    out["refs"] = np.array(refs, dtype=object)
    if cache:   # restart-safe: written under a temporary name and renamed
        np.savez(cf + ".partial.npz", **out); os.replace(cf + ".partial.npz", cf)
    return out


def correct_vec(rd, tr, coord="hs37d5"):
    """correct / aligned arrays; ev = evaluable (truth exists in this coordinate system)"""
    refs = list(rd["refs"]); rm = {r: i for i, r in enumerate(refs)}
    if coord == "hs37d5":
        tc = tr.contig.map(lambda c: rm.get(c, -2)).values; tp = tr.start0.values; ev = np.ones(len(tr), bool)
    else:
        ev = tr.contig38.notna().values
        tc = tr.contig38.map(lambda c: rm.get(c, -2) if isinstance(c, str) else -2).values
        tp = np.where(ev, tr.start38.fillna(0).values, 0).astype(np.int64)
    cor = rd["al"] & ev & (rd["tid"] == tc) & (np.abs(rd["pos"] - tp) <= TOL)
    return cor, ev


def summarize(arm_label, al, cor, mq, ev, st, direct=None, q=25, strata_keep=None, extra=None):
    """one row per stratum: n_correct/n_incorrect at MAPQ>=q (gw read set) and, if direct=(al,cor,mq) given,
    T10-style net gains plus read-level gains (reads confident in the arm but not in direct)."""
    rows = []
    gw = st["_gw"]
    conf = al & (mq >= q) & ev
    if direct is not None:
        dal, dcor, dmq = direct; dconf = dal & (dmq >= q) & ev
    for s, m in st.items():
        if s.startswith("_") or (strata_keep and s not in strata_keep): continue
        mm = m & gw & ev
        r = dict(arm=arm_label, stratum=s, n_reads=int(mm.sum()), n_correct=int((conf & cor & mm).sum()), n_incorrect=int((conf & ~cor & mm).sum()))
        if direct is not None:
            r["n_correct_direct"] = int((dconf & dcor & mm).sum()); r["n_incorrect_direct"] = int((dconf & ~dcor & mm).sum())
            r["gained_correct_net"] = r["n_correct"] - r["n_correct_direct"]; r["gained_incorrect_net"] = r["n_incorrect"] - r["n_incorrect_direct"]
            gc, gi = r["gained_correct_net"], r["gained_incorrect_net"]
            r["pct_gained_incorrect_net"] = 100 * gi / (gc + gi) if (gc > 0 and gi >= 0 and gc + gi > 0) else np.nan
            new = conf & ~dconf & mm; lost = dconf & ~conf & mm
            # read-level: reads confident only in the arm (new) and only in direct (lost); a read confident in both
            # but placed differently is counted in changed_*
            r["new_conf_correct"] = int((new & cor).sum()); r["new_conf_incorrect"] = int((new & ~cor).sum())
            r["lost_conf_correct"] = int((lost & dcor).sum()); r["lost_conf_incorrect"] = int((lost & ~dcor).sum())
            both = conf & dconf & mm
            r["both_conf_now_correct_was_incorrect"] = int((both & cor & ~dcor).sum()); r["both_conf_now_incorrect_was_correct"] = int((both & ~cor & dcor).sum())
            nn = r["new_conf_correct"] + r["new_conf_incorrect"]
            r["precision_new_conf"] = r["new_conf_correct"] / nn if nn else np.nan
            r["err_rate_pct"] = 100 * r["n_incorrect"] / (r["n_correct"] + r["n_incorrect"]) if (r["n_correct"] + r["n_incorrect"]) else np.nan
            r["err_rate_direct_pct"] = 100 * r["n_incorrect_direct"] / (r["n_correct_direct"] + r["n_incorrect_direct"]) if (r["n_correct_direct"] + r["n_incorrect_direct"]) else np.nan
        if extra: r.update(extra)
        rows.append(r)
    return rows
