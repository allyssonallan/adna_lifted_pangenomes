"""Per-read records as analysis/review_checks/code/extract.py (commit 2220436; same fields, same hashing, same
5' convention of the fixed version), plus counts restricted to the read interior after clipping CLIP bases from
each read end (query positions CLIP .. L-CLIP-1):
  de10/ot10/ind10 = damage-type mismatches, other mismatches, indel operations whose query offset lies in the interior.
Direct arms only (the divergence metric uses the four direct alignments).
Usage: G20_extract_clip.py <bams_dir> <sample> <arm> <group 0-5> <out.npz> [clip=10]"""
import sys, os, re, array, hashlib, numpy as np, pysam
GROUPS = [["1","2"],["3","4","5"],["6","7","8","9"],["10","11","12","13","14"],["15","16","17","18","19"],["20","21","22","X","Y"]]
CIDX = {c:i+1 for i,c in enumerate([str(i) for i in range(1,23)]+["X","Y"])}
MDRE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
def mmcount(r, clip):
    L = r.query_length; lo, hi = clip, L - clip
    nm = r.get_tag("NM")
    if nm == 0: return 0,0,0,0,0,0
    cig = r.cigartuples
    indel = indel_c = 0; q = 0
    for op, ln in cig:
        if op == 1 or op == 2:
            indel += 1
            if lo <= q < hi: indel_c += 1
        if op in (0, 1, 4, 7, 8): q += ln
    deam = other = deam_c = other_c = 0
    seq = r.query_sequence
    if len(cig) == 1:
        i = 0
        for m in MDRE.finditer(r.get_tag("MD")):
            a,b,c = m.groups()
            if a: i += int(a)
            elif c:
                rb = c.upper(); qb = seq[i]
                inner = lo <= i < hi
                if (rb == "C" and qb == "T") or (rb == "G" and qb == "A"):
                    deam += 1; deam_c += inner
                else:
                    other += 1; other_c += inner
                i += 1
    else:
        for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if rb.islower():
                u = rb.upper(); qb = seq[qp]; inner = lo <= qp < hi
                if (u == "C" and qb == "T") or (u == "G" and qb == "A"):
                    deam += 1; deam_c += inner
                else:
                    other += 1; other_c += inner
    c = lambda x: min(x, 254)
    return c(deam), c(other), c(indel), c(deam_c), c(other_c), c(indel_c)
def main(FULL, S, arm, g, out, clip=10):
    bam = f"{FULL}/{S}/{S}.{arm}.bam"
    A = {k: array.array(t) for k, t in dict(h="Q", mq="B", ch="B", p5="i", st="B", ql="H", col="B", de="B", ot="B", ind="B",
                                            de10="B", ot10="B", ind10="B").items()}
    b2 = hashlib.blake2b
    with pysam.AlignmentFile(bam, threads=2) as f:
        names = {c.replace("chr",""): c for c in f.references}
        for c in GROUPS[g]:
            if c not in names: continue
            ci = CIDX[c]
            for r in f.fetch(names[c]):
                fl = r.flag
                if fl & 0x904: continue
                mq = r.mapping_quality; qn = r.query_name
                A["h"].append(int.from_bytes(b2(qn.encode(), digest_size=8).digest(), "little"))
                A["mq"].append(mq); A["ch"].append(ci)
                rev = 1 if fl & 16 else 0
                A["p5"].append(r.reference_end - 1 if rev else r.reference_start); A["st"].append(rev)
                A["ql"].append(r.query_length); A["col"].append(1 if qn.startswith("M_") else 0)
                v = mmcount(r, clip) if mq >= 25 else (255,) * 6
                for k, x in zip(("de","ot","ind","de10","ot10","ind10"), v): A[k].append(x)
    dt = dict(h=np.uint64, mq=np.uint8, ch=np.uint8, p5=np.int32, st=np.uint8, ql=np.uint16, col=np.uint8)
    d = {k: np.frombuffer(v, dtype=dt.get(k, np.uint8)) for k, v in A.items()}
    tmp = out + ".tmp.npz"; np.savez(tmp, **d); os.replace(tmp, out)
    return len(A["h"])
if __name__ == "__main__":
    FULL, S, arm, g, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
    clip = int(sys.argv[6]) if len(sys.argv) > 6 else 10
    print(S, arm, g, main(FULL, S, arm, g, out, clip), flush=True)
