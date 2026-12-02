#!/usr/bin/env python3
"""MHC track, step 1: per library x arm extraction of the MHC window (+/- 1 Mb, by BAM index) and all per-arm metrics.

Filters (identical in all 8 arms; the same filter + duplicate removal as scripts/12_call_variants.py `prep`):
    samtools view -b -F 0x900 <bam> <chrom>:<MHC-1Mb>-<MHC+1Mb>                      -> win/<lib>.<arm>.win.bam (all MAPQ)
    samtools view -u -F 0x904 -q 25 win.bam | samtools markdup -s -r - dedup.bam      -> confident, duplicate-removed reads
    (single-end reads: samtools markdup keys on unclipped 5' coordinate + strand and keeps the best base-quality read)
Mismatches are recomputed against the arm's own reference FASTA (not MD tags, which levioSAM2 may leave stale):
    other mismatch = any A/C/G/T mismatch except ref C -> read T and ref G -> read A (the damage-type classes excluded in
    10_full_compare.py); positions with N in read or reference are ignored; indel events = number of I + D CIGAR operations.
Outputs in <out>/<lib>/: <arm>.reads.parquet (every primary mapped read in the window), <arm>.region.tsv, <arm>.gene.tsv,
    <arm>.depth.npz (per-base arrays over the MHC window from confident deduplicated reads), <arm>.markdup.txt
Usage: mhc_01_extract_metrics.py <out> <threads> [lib ...]      (one process per library x arm, <threads> at a time)
"""
import os, subprocess, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd, pysam

R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
A = "annot"; PACK = "pack"; Q = 25; FLANK = 1_000_000; PAD = 2_000
REF = {"hs37d5": f"{R}/refs/hs37d5/hs37d5.fa", "grch38": f"{R}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna",
       "chm13": f"{R}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa", "cn1": f"{R}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa"}
ARM_BUILD = {"hs37d5": "hs37d5", "grch38": "grch38", "chm13": "chm13", "cn1": "cn1", "chm13_to_hs37d5": "hs37d5",
             "cn1_to_hs37d5": "hs37d5", "chm13_to_grch38": "grch38", "cn1_to_grch38": "grch38"}
def bam_path(lib, arm):
    return f"{R}/full/bams/{lib}/{lib}.{arm}{'-final' if '_to_' in arm else ''}.bam"
VALID = np.zeros(256, bool); VALID[[65, 67, 71, 84]] = True
cA, cC, cG, cT = 65, 67, 71, 84

class Build:
    def __init__(self, b):
        self.b = b
        c, s, e = open(f"{PACK}/{b}/strata/MHC.bed").read().split()[:3]
        self.chrom, self.s, self.e = c, int(s), int(e)
        self.ws, self.we = self.s - FLANK, self.e + FLANK          # extraction window
        self.off = self.ws - PAD; self.L = self.we - self.ws + 2 * PAD
        g = pd.read_csv(f"{A}/{b}.genes.tsv", sep="\t")
        self.genes = ["."] + g.gene.tolist(); idx = {n: i for i, n in enumerate(self.genes)}
        self.gtab = g
        self.cds_id = np.zeros(self.L, np.int16); self.body_id = np.zeros(self.L, np.int16); self.nc_id = np.zeros(self.L, np.int16)
        cl = lambda x: min(max(x - self.off, 0), self.L)
        coding = g[g.cds_bp > 0].assign(len=lambda d: d.body_end - d.body_start).sort_values("len", ascending=False)
        for r in coding.itertuples(): self.body_id[cl(r.body_start):cl(r.body_end)] = idx[r.gene]      # smaller bodies overwrite larger
        nc = g[g.cds_bp == 0].assign(len=lambda d: d.body_end - d.body_start).sort_values("len", ascending=False)
        for r in nc.itertuples(): self.nc_id[cl(r.body_start):cl(r.body_end)] = idx[r.gene]
        self.cds_iv = {}
        for l in open(f"{A}/{b}.cds.bed"):
            f = l.split("\t"); nm = f[3].strip()
            self.cds_id[cl(int(f[1])):cl(int(f[2]))] = idx[nm]; self.cds_iv.setdefault(nm, []).append((int(f[1]), int(f[2])))
        self.sub_id = np.zeros(self.L, np.int8); self.subnames = [".", "classI", "classIII", "classII"]
        for l in open(f"{A}/{b}.subregions.bed"):
            f = l.split(); self.sub_id[cl(int(f[1])):cl(int(f[2]))] = self.subnames.index(f[3])
        with pysam.FastaFile(REF[b]) as fa:
            self.ref = np.frombuffer(fa.fetch(c, self.off, self.off + self.L).upper().encode(), np.uint8)

def one(task):
    lib, arm, out = task
    t0 = time.time()
    B = Build(ARM_BUILD[arm]); d = f"{out}/{lib}"; os.makedirs(d, exist_ok=True); os.makedirs(f"{out}/win", exist_ok=True)
    if os.path.exists(f"{d}/{arm}.done"): return f"{lib} {arm} cached"
    win, ded = f"{out}/win/{lib}.{arm}.win.bam", f"{out}/win/{lib}.{arm}.dedup.bam"
    reg = f"{B.chrom}:{B.ws + 1}-{B.we}"
    subprocess.run(f"samtools view -b -F 0x900 -o {win} {bam_path(lib, arm)} {reg} && samtools index {win}", shell=True, check=True)
    subprocess.run(f"set -o pipefail; samtools view -u -F 0x904 -q {Q} {win} | samtools markdup -s -r - {ded} 2> {d}/{arm}.markdup.txt",
                   shell=True, check=True, executable="/bin/bash")
    with pysam.AlignmentFile(ded) as f: kept_names = {r.query_name for r in f}
    L, off, ref = B.L, B.off, B.ref
    depth = np.zeros(L, np.int32); nval = np.zeros(L, np.int32); mmo = np.zeros(L, np.int32); mmd = np.zeros(L, np.int32)
    indel = np.zeros(L, np.int32)
    cols = {k: [] for k in ("name", "start", "end", "rev", "mapq", "kept", "gene", "feat", "sub", "in_mhc", "rlen", "aligned", "mm_other", "mm_deam", "indel_ev")}
    n_unmapped = 0
    with pysam.AlignmentFile(win) as f:
        for r in f:
            if r.is_unmapped: n_unmapped += 1; continue
            st, en, mq = r.reference_start, r.reference_end, r.mapping_quality
            a0, b0 = st - off, en - off
            if a0 < 0 or b0 > L: continue                                  # cannot happen with PAD = 2 kb; guard only
            conf = mq >= Q; kept = conf and r.query_name in kept_names
            sl = B.cds_id[a0:b0]
            if sl.any(): gi = int(np.bincount(sl[sl > 0]).argmax()); feat = 1
            else:
                sl = B.body_id[a0:b0]
                if sl.any(): gi = int(np.bincount(sl[sl > 0]).argmax()); feat = 2
                else:
                    sl = B.nc_id[a0:b0]
                    if sl.any(): gi = int(np.bincount(sl[sl > 0]).argmax()); feat = 3
                    else: gi = 0; feat = 0
            al = mo = md = ie = 0
            if conf:
                q = np.frombuffer(r.query_sequence.encode(), np.uint8); qp = 0; rp = a0
                for op, ln in r.cigartuples:
                    if op == 0 or op == 7 or op == 8:
                        x = ref[rp:rp + ln]; y = q[qp:qp + ln]
                        v = VALID[x] & VALID[y]; m = (x != y) & v
                        dm = m & (((x == cC) & (y == cT)) | ((x == cG) & (y == cA)))
                        nv = int(v.sum()); nm = int(m.sum()); nd = int(dm.sum())
                        al += nv; md += nd; mo += nm - nd
                        if kept:
                            depth[rp:rp + ln] += 1; nval[rp:rp + ln] += v
                            if nm: mmd[rp:rp + ln] += dm; mmo[rp:rp + ln] += m & ~dm
                        qp += ln; rp += ln
                    elif op == 1:
                        ie += 1; qp += ln
                        if kept: indel[min(rp, L - 1)] += 1
                    elif op == 2:
                        ie += 1
                        if kept: indel[rp] += 1
                        rp += ln
                    elif op == 3: rp += ln
                    elif op == 4: qp += ln
            c = cols
            c["name"].append(r.query_name); c["start"].append(st); c["end"].append(en); c["rev"].append(r.is_reverse); c["mapq"].append(mq)
            c["kept"].append(kept); c["gene"].append(gi); c["feat"].append(feat); c["sub"].append(int(B.sub_id[(a0 + b0) // 2]))
            c["in_mhc"].append(en > B.s and st < B.e); c["rlen"].append(r.query_length)
            c["aligned"].append(al); c["mm_other"].append(mo); c["mm_deam"].append(md); c["indel_ev"].append(ie)
    df = pd.DataFrame({"name": cols["name"], "start": np.array(cols["start"], np.int32), "end": np.array(cols["end"], np.int32),
                       "rev": np.array(cols["rev"], bool), "mapq": np.array(cols["mapq"], np.uint8), "kept": np.array(cols["kept"], bool),
                       "gene_i": np.array(cols["gene"], np.int16), "feat": np.array(cols["feat"], np.int8), "sub": np.array(cols["sub"], np.int8),
                       "in_mhc": np.array(cols["in_mhc"], bool), "rlen": np.array(cols["rlen"], np.int16),
                       "aligned": np.array(cols["aligned"], np.int16), "mm_other": np.array(cols["mm_other"], np.int16),
                       "mm_deam": np.array(cols["mm_deam"], np.int16), "indel_ev": np.array(cols["indel_ev"], np.int8)})
    df["gene"] = pd.Categorical.from_codes(df.gene_i.values, categories=B.genes)
    df["feature"] = pd.Categorical.from_codes(df.feat.values, categories=["intergenic", "cds", "gene_body_noncds", "noncoding_gene"])
    df["subregion"] = pd.Categorical.from_codes(df["sub"].values, categories=["flank", "classI", "classIII", "classII"])
    df.drop(columns=["gene_i", "feat", "sub"]).to_parquet(f"{d}/{arm}.reads.parquet", index=False)
    np.savez_compressed(f"{d}/{arm}.depth.npz", depth=depth.astype(np.uint16), offset=off, chrom=B.chrom)

    # ---------------- region table ----------------
    def posstats(mask):
        dd = depth[mask]; al = int(nval[mask].sum())
        return dict(region_bp=int(mask.sum()), bases_ge1x=int((dd >= 1).sum()), bases_ge3x=int((dd >= 3).sum()),
                    mean_depth=float(dd.mean()) if dd.size else np.nan, aligned_bases=al,
                    mm_other=int(mmo[mask].sum()), mm_deam=int(mmd[mask].sum()), indel_events=int(indel[mask].sum()))
    def readstats(sel):
        x = df[sel]
        return dict(reads_mapped_raw=len(x), reads_mapq_lt25_raw=int((x.mapq < Q).sum()), reads_mapq0_raw=int((x.mapq == 0).sum()),
                    reads_conf_raw=int((x.mapq >= Q).sum()), reads_conf_dedup=int(x.kept.sum()))
    mhc_mask = B.sub_id > 0; cds_mask = (B.cds_id > 0) & mhc_mask
    oncds = (df.feat == 1).values & df.in_mhc.values
    rrows = []
    base = dict(library=lib, arm=arm, build=B.b)
    rrows.append({**base, "region": "MHC", **readstats(df.in_mhc.values), **posstats(mhc_mask)})
    rrows.append({**base, "region": "MHC_CDS", **readstats(oncds), **posstats(cds_mask)})
    for i, nm in enumerate(B.subnames):
        if i == 0: continue
        rrows.append({**base, "region": nm, **readstats((df["sub"] == i).values), **posstats(B.sub_id == i)})
        rrows.append({**base, "region": nm + "_CDS", **readstats((df["sub"] == i).values & (df.feat == 1).values), **posstats((B.sub_id == i) & (B.cds_id > 0))})
    pd.DataFrame(rrows).to_csv(f"{d}/{arm}.region.tsv", sep="\t", index=False)

    # ---------------- gene table (genes whose body overlaps the MHC interval) ----------------
    g = B.gtab[B.gtab.in_mhc == 1]
    gi_of = {n: i for i, n in enumerate(B.genes)}
    grp = df[df.in_mhc].groupby(["gene_i", "feat"], observed=True).agg(mapped=("mapq", "size"), lt25=("mapq", lambda s: int((s < Q).sum())),
                                                                       q0=("mapq", lambda s: int((s == 0).sum())), kept=("kept", "sum"))
    def rc(gi, feats):
        tot = dict(mapped=0, lt25=0, q0=0, kept=0)
        for ft in feats:
            if (gi, ft) in grp.index:
                rr = grp.loc[(gi, ft)]
                for k in tot: tot[k] += int(rr[k])
        return dict(reads_mapped_raw=tot["mapped"], reads_mapq_lt25_raw=tot["lt25"], reads_mapq0_raw=tot["q0"],
                    reads_conf_raw=tot["mapped"] - tot["lt25"], reads_conf_dedup=tot["kept"])
    grows = []
    for r in g.itertuples():
        gi = gi_of[r.gene]
        bm = np.zeros(L, bool); bm[max(r.body_start - off, 0):max(r.body_end - off, 0)] = True
        feats_body = (1, 2) if r.cds_bp > 0 else (3,)
        grows.append({**base, "gene": r.gene, "biotype": r.biotype, "feature": "gene_body", "model_source": r.model_source, **rc(gi, feats_body), **posstats(bm)})
        if r.cds_bp > 0:
            cm = np.zeros(L, bool)
            for x, y in B.cds_iv[r.gene]: cm[max(x - off, 0):max(y - off, 0)] = True
            grows.append({**base, "gene": r.gene, "biotype": r.biotype, "feature": "cds", "model_source": r.model_source, **rc(gi, (1,)), **posstats(cm)})
    pd.DataFrame(grows).to_csv(f"{d}/{arm}.gene.tsv", sep="\t", index=False)
    open(f"{d}/{arm}.done", "w").write(f"{time.time() - t0:.1f}\n")
    return f"{lib} {arm} reads={len(df)} conf_dedup_mhc={int((df.kept & df.in_mhc).sum())} unmapped_in_window={n_unmapped} {time.time() - t0:.0f}s"

if __name__ == "__main__":
    out, nthr = sys.argv[1], int(sys.argv[2])
    libs = sys.argv[3:] or sorted(os.listdir(f"{R}/full/bams"))
    tasks = [(l, a, out) for l in libs for a in ARM_BUILD]
    tasks.sort(key=lambda t: -os.path.getsize(bam_path(t[0], t[1])))
    with Pool(nthr) as p:
        for msg in p.imap_unordered(one, tasks, chunksize=1): print(msg, flush=True)
