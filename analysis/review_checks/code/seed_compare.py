"""Compare bwa aln -l 32 and -l 1024 on the same reads: MAPQ>=25 nuclear yield per reference, reads lost/gained,
and damage-type / other mismatches of lost, gained and shared reads (MD tag). Usage: seed_compare.py <seed_dir>"""
import sys, os, re, pysam, numpy as np, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "seed"
NUC = {str(i) for i in range(1, 23)} | {"X", "Y"}; NUC |= {"chr" + c for c in NUC}
MDRE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
def counts(r):
    seq = r.query_sequence; deam = other = 0
    for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
        if rb.islower():
            u = rb.upper(); q = seq[qp]
            if (u == "C" and q == "T") or (u == "G" and q == "A"): deam += 1
            else: other += 1
    return deam, other, len(seq)
def load(p):
    d = {}
    with pysam.AlignmentFile(p) as f:
        for r in f.fetch(until_eof=True):
            if r.flag & 0x904 or r.mapping_quality < 25 or r.reference_name not in NUC: continue
            d[r.query_name] = (r.reference_name, r.reference_start) + counts(r)
    return d
rows = []
for ref in ("hs37d5", "grch38", "chm13", "cn1"):
    a = load(f"{D}/{ref}.l32.bam"); b = load(f"{D}/{ref}.l1024.bam")
    lost = [b[q] for q in b if q not in a]; gained = [a[q] for q in a if q not in b]
    shared = [b[q] for q in b if q in a]
    moved = sum(1 for q in b if q in a and (a[q][0], a[q][1]) != (b[q][0], b[q][1]))
    def s(v, k): return round(float(np.mean([x[k] for x in v])), 3) if v else None
    def f(v, k, t): return round(100 * float(np.mean([x[k] >= t for x in v])), 1) if v else None
    rows.append(dict(reference=ref, q25_l1024=len(b), q25_l32=len(a), pct_change=round(100 * (len(a) - len(b)) / len(b), 3),
                     lost=len(lost), gained=len(gained), moved=moved,
                     lost_deam_per_read=s(lost, 2), shared_deam_per_read=s(shared, 2),
                     lost_other_per_read=s(lost, 3), shared_other_per_read=s(shared, 3),
                     lost_pct_ge2_deam=f(lost, 2, 2), shared_pct_ge2_deam=f(shared, 2, 2),
                     lost_pct_ge1_other=f(lost, 3, 1), shared_pct_ge1_other=f(shared, 3, 1),
                     lost_mean_len=s(lost, 4), shared_mean_len=s(shared, 4),
                     shared_deam_per_read_l1024_total=round(sum(x[2] for x in b.values()) / len(b), 4),
                     deam_per_read_l32_total=round(sum(x[2] for x in a.values()) / len(a), 4)))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f"{D}/seed_compare_Enoque65.tsv", sep="\t", index=False)
