#!/usr/bin/env python3
"""Localise and test reads in reference sequence that GRCh37 / GRCh38 (or the other T2T assembly) lack.

Stage 'extract' (per sample, per T2T reference):
  MAPQ>=Q primary reads overlapping the union of 'new sequence' BEDs -> full/newreg/<ref>/<sample>.bam (dup-marked)
  Their QNAMEs are looked up in the direct hs37d5 and GRCh38 BAMs (samtools view -N) to see where GRC put them.
Stage 'pool' (all samples):
  read table (sample, locus, MAPQ, X0/X1, NM, length, 5'C->T, duplicate flag, GRC placement)
  loci = reads merged across samples (bedtools merge -d 1000); per locus: reads, dedup reads, samples, MAPQ, unique
  best hit (X0==1, X1==0), damage, length; annotated with region sets, CHM13 genes/exons (GENCODE CAT/Liftoff),
  censat, RepeatMasker class, segmental duplications, short-read accessibility mask, hs1-only accessible sequence.
Usage: 11_new_regions.py extract <sample> <ref:chm13|cn1> <full_dir> [mapq]
       11_new_regions.py pool <ref> <full_dir> <out_dir> [mapq]
"""
import collections, gzip, os, subprocess, sys
import pandas as pd, pysam

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
COMP = str.maketrans("ACGTN", "TGCAN")
A = f"{ROOT}/annot/chm13"
SETS = {"chm13": {"absent_hg19_lvs2": "chains/chm13v2-hs37d5.commit_source.bed",
                  "absent_GRCh38_lvs2": "chains/chm13v2-grch38.commit_source.bed",
                  "absent_hs37d5_chain": "chains/chm13v2-hs37d5.chaingaps.bed",
                  "absent_GRCh38_chain": "chains/chm13v2-grch38.chaingaps.bed",
                  "absent_CN1_chain": "chains/chm13-cn1.targetgaps.bed"},
        "cn1": {"absent_hs37d5_chain": "chains/cn1-hs37d5.selfbuilt.commit_source.bed",
                "absent_GRCh38_chain": "chains/cn1-grch38.selfbuilt.commit_source.bed",
                "absent_CHM13_chain": "chains/cn1-chm13.selfbuilt.commit_source.bed"}}


def sh(cmd):
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout


def union_bed(ref, full):
    u = f"{full}/newreg/{ref}.union.bed"
    if not os.path.exists(u):
        os.makedirs(os.path.dirname(u), exist_ok=True)
        beds = " ".join(f"{ROOT}/{b}" for b in SETS[ref].values() if os.path.exists(f"{ROOT}/{b}"))
        # mtDNA is never lifted (rCRS in every reference), so it is not 'new sequence'
        sh(f"cat {beds} | cut -f1-3 | grep -vE '^(chrM|MT)\\b' | sort -k1,1 -k2,2n | bedtools merge > {u}.tmp && mv {u}.tmp {u}")
    return u


def extract(S, ref, full, Q):
    d = f"{full}/newreg/{ref}"; os.makedirs(d, exist_ok=True)
    bam = f"{full}/bams/{S}/{S}.{ref}.bam"; u = union_bed(ref, full); o = f"{d}/{S}.bam"
    sh(f"samtools view -u -F 0x904 -q {Q} -M -L {u} {bam} | samtools markdup -s -O BAM - {o} 2> {d}/{S}.markdup.txt"
       f" && samtools index {o}")
    sh(f"samtools view {o} | cut -f1 | sort -u > {d}/{S}.names")
    for g in ("hs37d5", "grch38"):
        sh(f"samtools view -F 0x900 -N {d}/{S}.names {full}/bams/{S}/{S}.{g}.bam | cut -f1-5 > {d}/{S}.in_{g}.tsv")


def load_bed_intervals(path, name_col=3):
    iv = collections.defaultdict(list)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        for l in f:
            if l.startswith(("#", "track", "browser")):
                continue
            p = l.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            iv[p[0]].append((int(p[1]), int(p[2]), p[name_col] if len(p) > name_col else ""))
    return iv


def overlap_ann(loci, iv, how="names"):
    """loci: DataFrame chrom,start,end -> list of overlapping names / overlapped bp."""
    out = []
    import bisect
    idx = {c: sorted(v) for c, v in iv.items()}
    starts = {c: [x[0] for x in v] for c, v in idx.items()}
    maxlen = {c: max((x[1] - x[0]) for x in v) for c, v in idx.items()}
    for c, s, e in zip(loci.chrom, loci.start, loci.end):
        if c not in idx:
            out.append("" if how == "names" else 0); continue
        i = bisect.bisect_left(starts[c], s - maxlen[c])
        names, bp = collections.Counter(), 0
        for a, b, n in idx[c][i:]:
            if a >= e:
                break
            if b > s:
                ov = min(b, e) - max(a, s); names[n] += ov; bp += ov
        out.append(";".join(k for k, _ in names.most_common(3)) if how == "names" else bp)
    return out


def pool(ref, full, outd, Q):
    os.makedirs(outd, exist_ok=True)
    d = f"{full}/newreg/{ref}"
    samples = sorted(f[:-4] for f in os.listdir(d) if f.endswith(".bam"))
    rows = []
    for S in samples:
        grc = {}
        for g in ("hs37d5", "grch38"):
            p = f"{d}/{S}.in_{g}.tsv"
            if os.path.exists(p):
                for l in open(p):
                    q = l.rstrip("\n").split("\t")
                    grc.setdefault(q[0], {})[g] = ("unmapped" if int(q[1]) & 4 else q[2], int(q[4]))
        with pysam.AlignmentFile(f"{d}/{S}.bam") as f:
            for r in f.fetch(until_eof=True):
                seq = r.query_sequence; L = r.query_length
                # terminal damage on the molecule: 5' C->T and 3' G->A (no-indel reads; reference from MD).
                # Both ends are kept: some exported libraries carry the damage signal on the opposite end
                # (read orientation flipped relative to the molecule).
                c5 = g3 = None
                rseq = r.get_reference_sequence().upper() if r.has_tag("MD") else ""
                if rseq and len(rseq) == L:
                    mref, ms = (rseq.translate(COMP)[::-1], seq.translate(COMP)[::-1]) if r.is_reverse else (rseq, seq)
                    if mref[0] == "C":
                        c5 = int(ms[0] == "T")
                    if mref[-1] == "G":
                        g3 = int(ms[-1] == "A")
                g = grc.get(r.query_name, {})
                rows.append({"sample": S, "chrom": r.reference_name, "start": r.reference_start, "end": r.reference_end,
                             "mapq": r.mapping_quality, "len": L, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                             "x0": r.get_tag("X0") if r.has_tag("X0") else None,
                             "x1": r.get_tag("X1") if r.has_tag("X1") else None,
                             "dup": int(r.is_duplicate), "c5_CtoT": c5, "g3_GtoA": g3,
                             "hs37d5_chrom": g.get("hs37d5", ("absent", 0))[0], "hs37d5_mapq": g.get("hs37d5", (None, None))[1],
                             "grch38_chrom": g.get("grch38", ("absent", 0))[0], "grch38_mapq": g.get("grch38", (None, None))[1]})
    R = pd.DataFrame(rows)
    R.to_csv(f"{outd}/{ref}_newregion_reads.tsv.gz", sep="\t", index=False)
    if R.empty:
        return
    # loci across samples
    tmp = f"{outd}/{ref}.reads.bed"
    R[["chrom", "start", "end"]].sort_values(["chrom", "start"]).to_csv(tmp, sep="\t", header=False, index=False)
    sh(f"bedtools merge -d 1000 -i {tmp} > {outd}/{ref}.loci.bed")
    loci = pd.read_csv(f"{outd}/{ref}.loci.bed", sep="\t", header=None, names=["chrom", "start", "end"])
    loci["locus"] = [f"{ref}:{c}:{s}-{e}" for c, s, e in zip(loci.chrom, loci.start, loci.end)]
    # assign reads to loci
    import bisect
    li = {c: g.sort_values("start") for c, g in loci.groupby("chrom")}
    lid = []
    for c, s in zip(R.chrom, R.start):
        g = li[c]; i = bisect.bisect_right(g.start.values, s) - 1
        lid.append(g.locus.values[i])
    R["locus"] = lid
    R["uniq"] = ((R.x0 == 1) & (R.x1.fillna(0) == 0)).astype(int)
    R["grc_h37_conf"] = (R.hs37d5_mapq.fillna(0) >= Q).astype(int)
    R["grc_h38_conf"] = (R.grch38_mapq.fillna(0) >= Q).astype(int)
    agg = R.groupby("locus").agg(reads=("sample", "size"), dedup_reads=("dup", lambda x: int((x == 0).sum())),
                                 samples=("sample", "nunique"), mean_mapq=("mapq", "mean"), pct_unique=("uniq", "mean"),
                                 c5_CtoT=("c5_CtoT", "mean"), g3_GtoA=("g3_GtoA", "mean"), mean_len=("len", "mean"), mean_nm=("nm", "mean"),
                                 pct_conf_in_hs37d5=("grc_h37_conf", "mean"), pct_conf_in_grch38=("grc_h38_conf", "mean"),
                                 top_hs37d5_contig=("hs37d5_chrom", lambda x: x.value_counts().index[0])).reset_index()
    loci = loci.merge(agg, on="locus")
    loci["length_bp"] = loci.end - loci.start
    for lab, b in SETS[ref].items():
        p = f"{ROOT}/{b}"
        if os.path.exists(p):
            loci[lab] = [int(x > 0) for x in overlap_ann(loci, load_bed_intervals(p), how="bp")]
    if ref == "chm13":
        ann = {"censat": (f"{A}/chm13v2.0_censat_v2.1.bed", 3), "repeatmasker": (f"{A}/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed", 3),
               "segdup": (f"{A}/chm13v2.0_SD.bed", 3), "hs1only_sr_accessible": (f"{A}/hs1_sraccess_hs1Only.bed", 3),
               "sr_accessible_mask": (f"{A}/combined_mask.named.bed", 3), "gene": (f"{A}/genes.bed", 3), "exon": (f"{A}/exons.bed", 3)}
    else:
        ann = {"gene": (f"{ROOT}/annot/cn1/genes.bed", 3), "exon": (f"{ROOT}/annot/cn1/exons.bed", 3)}
    for lab, (p, col) in ann.items():
        if os.path.exists(p):
            loci[lab] = overlap_ann(loci, load_bed_intervals(p, col), how="names")
    loci.sort_values("dedup_reads", ascending=False).to_csv(f"{outd}/{ref}_newregion_loci.tsv", sep="\t", index=False)
    print(ref, "loci", len(loci), "reads", len(R), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "extract":
        extract(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else 25)
    else:
        pool(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else 25)
