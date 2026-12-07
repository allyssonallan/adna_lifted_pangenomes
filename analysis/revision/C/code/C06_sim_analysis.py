#!/usr/bin/env python3
"""Track C analysis on simulated reads with known origin (one read set per call).

Arms scored (06_score_mapping.py rule, MAPQ>=25, genome-wide read set):
  direct_hs37d5, direct_grch38                      direct bwa aln mappings (project settings)
  <src>_to_<tgt>                                    project wrapper output (mapq:25 + hdist:5, BEDs, deferred <- direct)
  grch38_to_hs37d5, hs37d5_to_grch38                NEGATIVE CONTROLS, same wrapper, UCSC chains (C02/C03)
  union_mapq_<src>                                  per read, the better (higher MAPQ; tie -> direct) of direct hs37d5 and the
                                                    source alignment converted to hs37d5 coordinates (no commit rules)
  union_mapq_nm_<src>                               as above, ties broken by lower NM
  recon_<src>_mq25_hd5                              wrapper reconstructed from per-read features (equivalence check)
  upstream_*                                        unmodified levioSAM2 (see C07) if present
Sweep: commit MAPQ 20..37 x edit distance 2..10 x edit-distance definition (NM | NM without terminal damage-type
mismatches, k=3, k=5 | NM without any C>T/G>A in read orientation), applied in post-processing:
  commit = (lifted aligned & MAPQ_src >= m & lifted interval not in defer-target BED & ED <= h)
           | (source aligned & source interval overlaps commit-source BED)          [levioSAM2 commit_aln_dest | commit_aln_source]
  final record = lifted record if commit else the direct target record (wrapper default: deferred reads take the direct BAM record)
Usage: C06_sim_analysis.py <sample> [sweep_sources=chm13,cn1,grch38]
"""
import sys, os, subprocess, time
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import C_lib as L

S = sys.argv[1]
SWEEP_SRC = sys.argv[2].split(",") if len(sys.argv) > 2 else ["chm13", "cn1", "grch38"]
lib, dmg, _ = L.PROFILES[S]
B = f"{L.C}/sim/bams/{S}"
OUT = os.environ.get("C06_OUT", f"{L.C}/sim/results"); os.makedirs(OUT, exist_ok=True)   # C06_OUT: test runs
CF = "/home/test1/adna_clinical/leviosam2_experiments/chains_full"
CHAINS = {("chm13", "hs37d5"): f"{CF}/chm13v2-hs37d5", ("cn1", "hs37d5"): f"{CF}/cn1-hs37d5.selfbuilt",
          ("grch38", "hs37d5"): f"{L.C}/chains/grch38-hs37d5.ucsc", ("chm13", "grch38"): f"{CF}/chm13v2-grch38",
          ("cn1", "grch38"): f"{CF}/cn1-grch38.selfbuilt", ("hs37d5", "grch38"): f"{L.C}/chains/hs37d5-grch38.ucsc"}
KEEP = ["all", "contig_primary_1_22_X", "notdifficult", "alldifficult", "segdups", "lowmappability", "lowmap_or_segdup",
        "tandemrepeats_homopolymers", "gc_lt25_or_gt65", "MHC", "cds", "cmrg_genes", "chrX_PAR", "contig_hs37d5_decoy",
        "contig_GL_unplaced", "read_has_deamination"]
t0 = time.time()
def log(*a): print(f"[{time.time()-t0:7.0f}s]", *a, flush=True)

tr = L.truth(S); n = len(tr); st = L.strata(S)
log("truth", n, "strata", len(st))
rows = []; ext = dict(length_profile=lib, damage_level=dmg)

def bam(p): return p if os.path.exists(p + ".bai") else None

D = {}
for tgt in ("hs37d5", "grch38"):
    f = bam(f"{B}/{S}.{tgt}.bam")
    if f is None: continue
    rd = L.read_bam(f, n); cor, ev = L.correct_vec(rd, tr, tgt); D[tgt] = (rd, cor, ev)
    rows += L.summarize(f"direct_{tgt}", rd["al"], cor, rd["mq"], ev, st, direct=(rd["al"], cor, rd["mq"]), strata_keep=KEEP, extra=dict(ext, coord=tgt, source="-", kind="direct"))
    log("direct", tgt)

# wrapper outputs
for (src, tgt), ch in CHAINS.items():
    f = bam(f"{B}/{S}.{src}_to_{tgt}-final.bam")
    if f is None or tgt not in D: continue
    rd = L.read_bam(f, n); cor, ev = L.correct_vec(rd, tr, tgt); drd, dcor, _ = D[tgt]
    kind = "negative_control" if src in ("hs37d5", "grch38") else "t2t_lift"
    rows += L.summarize(f"{src}_to_{tgt}", rd["al"], cor, rd["mq"], ev, st, direct=(drd["al"], dcor, drd["mq"]), strata_keep=KEEP, extra=dict(ext, coord=tgt, source=src, kind=kind))
    log("wrapper", src, tgt)

def bed_overlap(rd, mask, bedfile, tag):
    """reads (mask) whose [pos, end) overlaps the BED by >= 1 bp (levioSAM2 -B 0 rule)"""
    refs = rd["refs"]; i = np.nonzero(mask & rd["al"])[0]
    tmp = f"{L.C}/tmp/C_ov.{S}.{tag}.bed"
    pd.DataFrame({"c": refs[rd["tid"][i]], "s": rd["pos"][i], "e": rd["end"][i], "i": i}).to_csv(tmp, sep="\t", header=False, index=False)
    o = subprocess.run(f"bedtools intersect -u -a {tmp} -b {bedfile} | cut -f4", shell=True, capture_output=True, text=True, check=True).stdout
    os.remove(tmp)
    m = np.zeros(n, bool)
    if o: m[np.array(o.split(), np.int64)] = True
    return m

sweep = []; equiv = []
for src in SWEEP_SRC:
    tgt = "hs37d5"; ch = CHAINS[(src, tgt)]
    fns = bam(f"{B}/{S}.{src}_to_{tgt}.nosplit.bam"); fsrc = bam(f"{B}/{S}.{src}.bam")
    if fns is None or fsrc is None: log("skip sweep", src); continue
    lrd = L.read_bam(fns, n, want_dam=True); srd = L.read_bam(fsrc, n)
    lcor, ev = L.correct_vec(lrd, tr, tgt); drd, dcor, _ = D[tgt]
    inR = bed_overlap(srd, srd["al"], f"{ch}.commit_source.bed", f"{src}.R")
    inD = bed_overlap(lrd, lrd["al"], f"{ch}.defer_target.bed", f"{src}.D")
    log("features", src, "inR", int(inR.sum()), "inD", int(inD.sum()))
    lal, lmq = lrd["al"], lrd["mq"]
    NMS = {"NM": lrd["nm"], "NM_excl_terminal3": lrd["nm"] - lrd["dam3"], "NM_excl_terminal5": lrd["nm"] - lrd["dam5"],
           "NM_excl_all_CT_GA": lrd["nm"] - lrd["damNone"]}
    rsrc = srd["al"] & inR
    def final(m, h, nmv):
        com = (lal & (lmq >= m) & ~inD & (nmv <= h)) | rsrc
        return com, np.where(com, lal, drd["al"]), np.where(com, lcor, dcor), np.where(com, lmq, drd["mq"])
    # equivalence: reconstructed 25/5 vs wrapper output, read by read
    fw = bam(f"{B}/{S}.{src}_to_{tgt}-final.bam")
    com, fal, fcor, fmq = final(25, 5, NMS["NM"])
    if fw is not None:
        w = L.read_bam(fw, n)
        wt = np.where(w["al"], w["refs"][np.maximum(w["tid"], 0)], ""); rt = np.where(fal, np.where(com, lrd["refs"][np.maximum(lrd["tid"], 0)], drd["refs"][np.maximum(drd["tid"], 0)]), "")
        rpos = np.where(com, lrd["pos"], drd["pos"])
        diff_al = int((w["al"] != fal).sum()); diff_pos = int((w["al"] & fal & ((wt != rt) | (w["pos"] != rpos))).sum())
        diff_mq = int((w["al"] & fal & (w["mq"] != fmq)).sum())
        wcor, _ = L.correct_vec(w, tr, tgt)
        diff_conf_cor = int((((w["mq"] >= 25) & w["al"] & wcor) != ((fmq >= 25) & fal & fcor)).sum())
        equiv.append(dict(sample=S, source=src, n_reads=n, n_committed_recon=int(com.sum()), diff_aligned=diff_al, diff_contig_or_pos=diff_pos,
                          diff_mapq=diff_mq, diff_confident_correct=diff_conf_cor))
        log("equivalence", equiv[-1])
    rows += L.summarize(f"recon_{src}_mq25_hd5", fal, fcor, fmq, ev, st, direct=(drd["al"], dcor, drd["mq"]), strata_keep=KEEP, extra=dict(ext, coord=tgt, source=src, kind="reconstructed"))
    # union baselines (no commit rules, no BEDs)
    for ul, tie_nm in (("union_mapq", False), ("union_mapq_nm", True)):
        better = lal & (~drd["al"] | (lmq > drd["mq"]))
        if tie_nm: better |= lal & drd["al"] & (lmq == drd["mq"]) & (lrd["nm"] < drd["nm"])
        rows += L.summarize(f"{ul}_{src}", np.where(better, lal, drd["al"]), np.where(better, lcor, dcor), np.where(better, lmq, drd["mq"]), ev, st,
                            direct=(drd["al"], dcor, drd["mq"]), strata_keep=KEEP, extra=dict(ext, coord=tgt, source=src, kind="union_baseline"))
    # upstream rule sets applied to bwa aln source alignments; deferred reads re-aligned with bwa mem (= direct bwa mem record)
    fm = bam(f"{B}/{S}.hs37d5.bwamem.bam")
    if fm is not None:
        mrd = L.read_bam(fm, n); mcor, _ = L.correct_vec(mrd, tr, tgt)
        for lab, com in (("upstream_rules_mq30_as100_hd5_bwaaln_src_bwamem_realign", rsrc),   # AS:i absent from bwa aln -> every read deferred except commit-source BED
                         ("upstream_rules_mq30_hd5_noAS_bwaaln_src_bwamem_realign", (lal & (lmq >= 30) & ~inD & (lrd["nm"] <= 5)) | rsrc)):
            rows += L.summarize(f"{lab}_{src}", np.where(com, lal, mrd["al"]), np.where(com, lcor, mcor), np.where(com, lmq, mrd["mq"]), ev, st,
                                direct=(drd["al"], dcor, drd["mq"]), strata_keep=KEEP, extra=dict(ext, coord=tgt, source=src, kind="upstream_preset"))
    # damage-aware edit distance at the default thresholds: how many commit decisions change
    for nml, nmv in NMS.items():
        c2, a2, k2, q2 = final(25, 5, nmv)
        rows += L.summarize(f"{src}_to_{tgt}_mq25_hd5_{nml}", a2, k2, q2, ev, st, direct=(drd["al"], dcor, drd["mq"]), strata_keep=KEEP,
                            extra=dict(ext, coord=tgt, source=src, kind="damage_edit_distance", n_commit_changed_vs_NM=int((c2 != com).sum())))
    # threshold sweep (fast path: strata x vectors matrix product; same definitions as L.summarize, checked below)
    keep = [k for k in KEEP if k in st]
    M = np.stack([st[k] & st["_gw"] & ev for k in keep], axis=1).astype(np.float32)
    dconf = drd["al"] & (drd["mq"] >= 25) & ev
    def fast(a2, k2, q2):
        conf = a2 & (q2 >= 25) & ev; new = conf & ~dconf; lost = dconf & ~conf; both = conf & dconf
        V = np.stack([conf & k2, conf & ~k2, dconf & dcor, dconf & ~dcor, new & k2, new & ~k2, lost & dcor, lost & ~dcor,
                      both & k2 & ~dcor, both & ~k2 & dcor], axis=1).astype(np.float32)
        return np.rint(M.T @ V).astype(np.int64)
    cols = ["n_correct", "n_incorrect", "n_correct_direct", "n_incorrect_direct", "new_conf_correct", "new_conf_incorrect",
            "lost_conf_correct", "lost_conf_incorrect", "both_conf_now_correct_was_incorrect", "both_conf_now_incorrect_was_correct"]
    nreads = M.sum(0).astype(np.int64)
    chk = None
    for nml, nmv in NMS.items():
        for m in range(20, 38):
            for h in range(2, 11):
                c2, a2, k2, q2 = final(m, h, nmv)
                X = fast(a2, k2, q2)
                for i, k in enumerate(keep):
                    r = dict(zip(cols, X[i].tolist())); r.update(stratum=k, n_reads=int(nreads[i]))
                    r["gained_correct_net"] = r["n_correct"] - r["n_correct_direct"]; r["gained_incorrect_net"] = r["n_incorrect"] - r["n_incorrect_direct"]
                    gc, gi = r["gained_correct_net"], r["gained_incorrect_net"]
                    r["pct_gained_incorrect_net"] = 100 * gi / (gc + gi) if (gc > 0 and gi >= 0 and gc + gi > 0) else np.nan
                    nn = r["new_conf_correct"] + r["new_conf_incorrect"]; r["precision_new_conf"] = r["new_conf_correct"] / nn if nn else np.nan
                    r["err_rate_pct"] = 100 * r["n_incorrect"] / (r["n_correct"] + r["n_incorrect"]) if (r["n_correct"] + r["n_incorrect"]) else np.nan
                    r.update(ext, source=src, target=tgt, nm_type=nml, commit_min_mapq=m, commit_max_ed=h, n_committed=int(c2.sum())); sweep.append(r)
                if nml == "NM" and m == 25 and h == 5:   # fast path equals L.summarize on this cell
                    ref = {r["stratum"]: r for r in L.summarize("x", a2, k2, q2, ev, st, direct=(drd["al"], dcor, drd["mq"]), strata_keep=keep)}
                    bad = [(r["stratum"], c) for r in sweep[-len(keep):] for c in cols if r[c] != ref[r["stratum"]][c]]
                    log("fast-path check", "OK" if not bad else bad[:5])
        log("sweep", src, nml)

# upstream workflow (C07) outputs, if present: bwa mem source -> leviosam2.py --use_preset -> bwa mem re-alignment
for f, lab, src in [(f"{B}/upstream/{S}.{s}_to_hs37d5.upstream-final.bam", f"upstream_workflow_bwamem_{s}_to_hs37d5", s) for s in ("chm13", "cn1")] + \
                   [(f"{B}/{S}.hs37d5.bwamem.bam", "direct_hs37d5_bwamem", "-")]:
    if bam(f) is None: continue
    rd = L.read_bam(f, n); cor, ev = L.correct_vec(rd, tr, "hs37d5"); drd, dcor, _ = D["hs37d5"]
    rows += L.summarize(lab, rd["al"], cor, rd["mq"], ev, st, direct=(drd["al"], dcor, drd["mq"]), strata_keep=KEEP, extra=dict(ext, coord="hs37d5", source=src, kind="upstream_preset"))
    log("upstream", lab)

def wr(df, f, **kw):   # restart-safe: .partial then rename
    df.to_csv(f + ".partial", sep="\t", index=False, **kw); os.replace(f + ".partial", f)
wr(pd.DataFrame(rows), f"{OUT}/C_arms.{S}.tsv", float_format="%.6g")
if sweep: wr(pd.DataFrame(sweep), f"{OUT}/C_sweep.{S}.tsv", float_format="%.6g")
if equiv: wr(pd.DataFrame(equiv), f"{OUT}/C_equivalence.{S}.tsv")
log("written")
