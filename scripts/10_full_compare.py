#!/usr/bin/env python3
"""Full-scale four-reference + levioSAM2 comparison (CN1, CHM13, GRCh38, GRCh37/hs37d5) for one sample.

Full-BAM metrics (samtools, index-based):
  yield.tsv        primary reads / nuclear MAPQ>=Q per arm (4 direct + 4 lifted)
  newseq.tsv       MAPQ>=Q reads in sequence absent from another reference (T2T BAMs; several BED definitions)
  clinvar.tsv      reads on ClinVar 2-star P/LP sites + sites with >=1 MAPQ>=Q read (GRCh37 arms)
Per-read metrics on a read-name-hash subsample (samtools --subsample is a hash of QNAME, so the SAME reads are drawn
from every arm):
  pattern.tsv      4-way confident-placement pattern (which references place the read at MAPQ>=Q)
  concord.tsv      direct GRC vs levioSAM2-lifted (same locus +-10 bp / moved / gained / lost)
  cn1_vs_chm13.tsv CN1 vs CHM13 placements compared in common GRCh38 and GRCh37 coordinates (via the lifted BAMs)
  mismatch.tsv     shared confident reads: deamination-type vs other mismatches, indels per read, per reference
  paired.tsv       paired per-read differences (other mismatches, indels) vs hs37d5 and CN1 vs CHM13, 95% CI
  damage.tsv       C->T at read 5' position 1 and G->A at 3' last position (forward-strand-normalised), per reference
Usage: 10_full_compare.py <sample> <full_dir> <out_dir> [mapq] [subsample_reads]
"""
import collections, os, subprocess, sys, random
import pandas as pd, pysam

S, FULL, OUT = sys.argv[1:4]
Q = int(sys.argv[4]) if len(sys.argv) > 4 else 25
NSUB = int(sys.argv[5]) if len(sys.argv) > 5 else 3_000_000
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
B = f"{FULL}/bams/{S}"
DIRECT = {"hs37d5": f"{B}/{S}.hs37d5.bam", "grch38": f"{B}/{S}.grch38.bam",
          "chm13": f"{B}/{S}.chm13.bam", "cn1": f"{B}/{S}.cn1.bam"}
LIFT = {f"{s}_to_{t}": f"{B}/{S}.{s}_to_{t}-final.bam" for s in ("chm13", "cn1") for t in ("hs37d5", "grch38")}
ARMS = {**DIRECT, **LIFT}
NUC = {str(i) for i in range(1, 23)} | {"X", "Y"}
NUC |= {f"chr{c}" for c in NUC}
NEWSEQ = {  # (T2T arm, label, bed)
    ("chm13", "absent_hg19 (lvs2-exp winnowmap2)", "chains/chm13v2-hs37d5.commit_source.bed"),
    ("chm13", "absent_GRCh38 (lvs2-exp winnowmap2)", "chains/chm13v2-grch38.commit_source.bed"),
    ("chm13", "absent_hs37d5 (chain gaps >=5kb)", "chains/chm13v2-hs37d5.chaingaps.bed"),
    ("chm13", "absent_GRCh38 (chain gaps >=5kb)", "chains/chm13v2-grch38.chaingaps.bed"),
    ("chm13", "absent_CN1 (chain gaps >=5kb)", "chains/chm13-cn1.targetgaps.bed"),
    ("cn1", "absent_hs37d5 (chain gaps >=5kb)", "chains/cn1-hs37d5.selfbuilt.commit_source.bed"),
    ("cn1", "absent_GRCh38 (chain gaps >=5kb)", "chains/cn1-grch38.selfbuilt.commit_source.bed"),
    ("cn1", "absent_CHM13 (chain gaps >=5kb)", "chains/cn1-chm13.selfbuilt.commit_source.bed"),
}
os.makedirs(OUT, exist_ok=True)


def run(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout


def nuclear_regions(bam):
    with pysam.AlignmentFile(bam) as f:
        return " ".join(c for c in f.references if c in NUC)


# ---------------- full-BAM metrics ----------------
yrows = []
total = None
for arm, bam in ARMS.items():
    if not os.path.exists(bam):
        continue
    prim = int(run(f"samtools view -c -@4 -F 0x900 {bam}"))
    q = int(run(f"samtools view -c -@4 -F 0x904 -q {Q} {bam} {nuclear_regions(bam)}"))
    yrows.append({"sample": S, "arm": arm, "primary_reads": prim, f"nuclear_mapq{Q}": q,
                  f"pct_mapq{Q}": round(100 * q / prim, 4) if prim else None})
    if arm == "hs37d5":
        total = prim
pd.DataFrame(yrows).to_csv(f"{OUT}/yield.tsv", sep="\t", index=False)

nrows = []
for arm, lab, bed in sorted(NEWSEQ):
    bed = f"{ROOT}/{bed}"
    if not (os.path.exists(bed) and os.path.exists(DIRECT[arm])):
        continue
    k = int(run(f"samtools view -c -@4 -F 0x904 -q {Q} -M -L {bed} {DIRECT[arm]}"))
    tot = next(r[f"nuclear_mapq{Q}"] for r in yrows if r["arm"] == arm)
    mb = sum(int(l.split()[2]) - int(l.split()[1]) for l in open(bed)) / 1e6
    nrows.append({"sample": S, "reference": arm, "region_set": lab, "region_Mb": round(mb, 1), f"reads_mapq{Q}": k,
                  "pct_of_confident": round(100 * k / tot, 4) if tot else None,
                  "reads_per_Mb": round(k / mb, 2) if mb else None})
pd.DataFrame(nrows).to_csv(f"{OUT}/newseq.tsv", sep="\t", index=False)

crows = []
for arm in ("hs37d5", "chm13_to_hs37d5", "cn1_to_hs37d5"):
    bam = ARMS[arm]
    if not os.path.exists(bam):
        continue
    out = run(f"samtools bedcov -Q {Q} -c -j {ROOT}/annot/clinvar_plp2star_sites.b37.bed {bam}")
    cnt = [int(l.split("\t")[-1]) for l in out.splitlines() if l]
    crows.append({"sample": S, "arm": arm, "clinvar_sites": len(cnt), "sites_ge1_read": sum(c > 0 for c in cnt),
                  "sites_ge3_reads": sum(c >= 3 for c in cnt), "sites_ge10_reads": sum(c >= 10 for c in cnt),
                  "reads_on_sites": sum(cnt)})
pd.DataFrame(crows).to_csv(f"{OUT}/clinvar.tsv", sep="\t", index=False)

# ---------------- subsample (same QNAMEs in every arm) ----------------
frac = min(0.999, NSUB / total) if total else 0.999
SUB = f"{FULL}/sub/{S}"
os.makedirs(SUB, exist_ok=True)
loc = {}
for arm, bam in ARMS.items():
    if not os.path.exists(bam):
        continue
    sb = f"{SUB}/{arm}.bam"
    if not os.path.exists(sb):
        run(f"samtools view -@4 -b -F 0x900 --subsample {frac:.6f} --subsample-seed 11 -o {sb} {bam}")
    d = {}
    with pysam.AlignmentFile(sb) as f:
        for r in f.fetch(until_eof=True):
            if r.is_unmapped:
                d[r.query_name] = None
            else:
                d[r.query_name] = (r.reference_name, r.reference_start, r.mapping_quality, r.is_reverse)
    loc[arm] = d


def conf(v):
    return v is not None and v[2] >= Q and v[0] in NUC


names = set(loc["hs37d5"])
order = ["hs37d5", "grch38", "chm13", "cn1"]
pat = collections.Counter()
for n in names:
    pat["".join("1" if conf(loc[a].get(n)) else "0" for a in order)] += 1
pd.DataFrame([{"sample": S, "pattern_h37_h38_chm13_cn1": k, "reads": v, "subsample_frac": frac}
              for k, v in sorted(pat.items())]).to_csv(f"{OUT}/pattern.tsv", sep="\t", index=False)


def compare(a, b, tol=10):
    c = collections.Counter()
    for n in names:
        x, y = loc[a].get(n), loc[b].get(n)
        cx, cy = conf(x), conf(y)
        if cx and cy:
            c["same_locus" if x[0] == y[0] and abs(x[1] - y[1]) <= tol else "different_locus"] += 1
        elif cy:
            c[f"only_{b}"] += 1
        elif cx:
            c[f"only_{a}"] += 1
        else:
            c["neither"] += 1
    return c


rows = []
for d, l in [("hs37d5", "chm13_to_hs37d5"), ("hs37d5", "cn1_to_hs37d5"), ("grch38", "chm13_to_grch38"),
             ("grch38", "cn1_to_grch38")]:
    if d in loc and l in loc:
        for k, v in compare(d, l).items():
            rows.append({"sample": S, "direct": d, "lifted": l, "category": k, "reads": v})
pd.DataFrame(rows).to_csv(f"{OUT}/concord.tsv", sep="\t", index=False)
rows = []
for t in ("grch38", "hs37d5"):
    a, b = f"chm13_to_{t}", f"cn1_to_{t}"
    if a in loc and b in loc:
        for k, v in compare(a, b).items():
            rows.append({"sample": S, "coords": t, "category": k.replace(a, "chm13").replace(b, "cn1"), "reads": v})
pd.DataFrame(rows).to_csv(f"{OUT}/cn1_vs_chm13.tsv", sep="\t", index=False)

# ---------------- mismatch / damage on shared confident reads ----------------
shared = [n for n in names if all(conf(loc[a].get(n)) for a in order)]
random.seed(7)
sub = set(random.sample(sorted(shared), min(300_000, len(shared))))
prof, dmg = {}, []
for a in order:
    p = {}
    c = collections.Counter()
    with pysam.AlignmentFile(f"{SUB}/{a}.bam") as f:
        for r in f.fetch(until_eof=True):
            if r.query_name not in sub or r.is_unmapped:
                continue
            seq = r.query_sequence
            L = r.query_length
            deam = other = 0
            for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
                rb_u = rb.upper()
                # read-orientation position (0 = 5' end of the molecule)
                pos5 = (L - 1 - qp) if r.is_reverse else qp
                base_r = seq[qp]
                # convert to molecule strand
                if r.is_reverse:
                    comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
                    rb_m, b_m = comp.get(rb_u, "N"), comp.get(base_r, "N")
                else:
                    rb_m, b_m = rb_u, base_r
                if pos5 == 0 and rb_m == "C":
                    c["C_at_5p1"] += 1; c["CtoT_at_5p1"] += b_m == "T"
                if pos5 == L - 1 and rb_m == "G":
                    c["G_at_3p1"] += 1; c["GtoA_at_3p1"] += b_m == "A"
                if 5 <= pos5 < L - 5 and rb_m == "C":
                    c["C_interior"] += 1; c["CtoT_interior"] += b_m == "T"
                if rb.islower():
                    if (rb_u == "C" and base_r == "T") or (rb_u == "G" and base_r == "A"):
                        deam += 1
                    else:
                        other += 1
            p[r.query_name] = (deam, other, sum(1 for op, _ in r.cigartuples if op in (1, 2)), L)
    prof[a] = p
    dmg.append({"sample": S, "reference": a, "reads": len(p),
                "CtoT_5p_pos1": round(c["CtoT_at_5p1"] / max(1, c["C_at_5p1"]), 4),
                "GtoA_3p_pos1": round(c["GtoA_at_3p1"] / max(1, c["G_at_3p1"]), 4),
                "CtoT_interior": round(c["CtoT_interior"] / max(1, c["C_interior"]), 5),
                "mean_len": round(sum(v[3] for v in p.values()) / max(1, len(p)), 2)})
pd.DataFrame(dmg).to_csv(f"{OUT}/damage.tsv", sep="\t", index=False)
mm = []
for a in order:
    v = list(prof[a].values()); n = len(v)
    mm.append({"sample": S, "reference": a, "shared_confident_in_subsample": len(shared), "analysed": n,
               "deam_mm_per_read": round(sum(x[0] for x in v) / n, 5) if n else None,
               "other_mm_per_read": round(sum(x[1] for x in v) / n, 5) if n else None,
               "indels_per_read": round(sum(x[2] for x in v) / n, 5) if n else None,
               "pct_zero_other_mm": round(100 * sum(1 for x in v if x[1] == 0) / n, 3) if n else None})
pd.DataFrame(mm).to_csv(f"{OUT}/mismatch.tsv", sep="\t", index=False)
pr = []
for base, arm in [("hs37d5", "grch38"), ("hs37d5", "chm13"), ("hs37d5", "cn1"), ("chm13", "cn1")]:
    for k, lab in [(1, "other_mm"), (2, "indels")]:
        d = [prof[arm][n][k] - prof[base][n][k] for n in sub if n in prof[arm] and n in prof[base]]
        if len(d) < 2:
            continue
        m = sum(d) / len(d); sd = (sum((x - m) ** 2 for x in d) / (len(d) - 1)) ** 0.5; se = sd / len(d) ** 0.5
        bm = sum(prof[base][n][k] for n in sub if n in prof[base]) / max(1, len(prof[base]))
        pr.append({"sample": S, "reference": arm, "baseline": base, "metric": lab, "paired_reads": len(d),
                   "mean_diff": round(m, 6), "ci95_low": round(m - 1.96 * se, 6), "ci95_high": round(m + 1.96 * se, 6),
                   "rel_change_pct": round(100 * m / bm, 2) if bm else None})
pd.DataFrame(pr).to_csv(f"{OUT}/paired.tsv", sep="\t", index=False)
print(S, "done", flush=True)
