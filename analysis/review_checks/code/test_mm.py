"""Check that extract.mmcount() equals the per-base count of scripts/10_full_compare.py on up to 200,000 confident reads of one chromosome (chr17 of Lindo125.cn1.bam has 69,259)."""
import os, sys, pysam, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extract
bam = extract.FULL + "/Lindo125/Lindo125.cn1.bam"
n = bad = nz = 0; t0 = time.time()
with pysam.AlignmentFile(bam) as f:
    for r in f.fetch("chr17"):
        if r.flag & 0x904 or r.mapping_quality < 25: continue
        a = extract.mmcount(r)
        seq = r.query_sequence; deam = other = 0
        for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if rb.islower():
                u = rb.upper(); q = seq[qp]
                if (u == "C" and q == "T") or (u == "G" and q == "A"): deam += 1
                else: other += 1
        b = (deam, other, sum(1 for op, _ in r.cigartuples if op in (1, 2)))
        n += 1; bad += a != b; nz += b != (0, 0, 0)
        if n >= 200000: break
print("reads", n, "nonzero", nz, "mismatching results", bad, round(time.time() - t0, 1), "s")
