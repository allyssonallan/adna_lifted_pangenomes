
"""Per-read records (hashed read name, MAPQ, chromosome, 5' position, strand, length, damage-type and other
mismatches, indels) from one BAM and one chromosome group; written as .npz for the joins below.
Usage: extract.py <sample> <arm> <group 0-5> <out.npz>"""
import sys, os, re, array, hashlib, numpy as np, pysam
ROOT = os.environ.get("LEVIOSAM2_ADNA_ROOT", ".")
FULL = os.environ.get("BAMS_DIR", os.path.join(ROOT, "full", "bams"))
GROUPS = [["1","2"],["3","4","5"],["6","7","8","9"],["10","11","12","13","14"],["15","16","17","18","19"],["20","21","22","X","Y"]]
CIDX = {c:i+1 for i,c in enumerate([str(i) for i in range(1,23)]+["X","Y"])}
DIRECT = ("hs37d5","grch38","chm13","cn1")
MDRE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
def mmcount(r):
    nm = r.get_tag("NM")
    if nm == 0: return 0,0,0
    cig = r.cigartuples
    indel = 0
    for op,_ in cig:
        if op == 1 or op == 2: indel += 1
    deam = other = 0
    if len(cig) == 1:
        seq = r.query_sequence; i = 0
        for m in MDRE.finditer(r.get_tag("MD")):
            a,b,c = m.groups()
            if a: i += int(a)
            elif c:
                rb = c.upper(); q = seq[i]
                if (rb == "C" and q == "T") or (rb == "G" and q == "A"): deam += 1
                else: other += 1
                i += 1
    else:
        seq = r.query_sequence
        for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if rb.islower():
                u = rb.upper(); q = seq[qp]
                if (u == "C" and q == "T") or (u == "G" and q == "A"): deam += 1
                else: other += 1
    return min(deam,254), min(other,254), min(indel,254)
def main(S, arm, g, out):
    direct = arm in DIRECT
    bam = f"{FULL}/{S}/{S}.{arm}.bam" if direct else f"{FULL}/{S}/{S}.{arm}-final.bam"
    H = array.array("Q"); MQ = array.array("B"); CH = array.array("B"); P5 = array.array("i"); ST = array.array("B"); QL = array.array("H")
    DE = array.array("B"); OT = array.array("B"); IN = array.array("B"); COL = array.array("B")
    b2 = hashlib.blake2b
    with pysam.AlignmentFile(bam, threads=2) as f:
        names = {c.replace("chr",""): c for c in f.references}
        for c in GROUPS[g]:
            if c not in names: continue
            ci = CIDX[c]
            for r in f.fetch(names[c]):
                fl = r.flag
                if fl & 0x904: continue
                mq = r.mapping_quality
                if (not direct) and mq < 25: continue
                qn = r.query_name
                H.append(int.from_bytes(b2(qn.encode(), digest_size=8).digest(), "little"))
                MQ.append(mq); CH.append(ci)
                rev = 1 if fl & 16 else 0
                # 5' end: last aligned base for reverse reads (0-based). The run of 2 Dec 2026 stored reference_end
                # (one past it); that offsets every reverse read by the same 1 bp, so duplicate sets were unchanged and
                # point-in-BED tests were off by 1 bp for reverse reads.
                P5.append(r.reference_end - 1 if rev else r.reference_start); ST.append(rev)
                if direct:
                    QL.append(r.query_length)
                    COL.append(1 if qn.startswith("M_") else 0)
                    if mq >= 25:
                        d,o,i = mmcount(r)
                    else:
                        d = o = i = 255
                    DE.append(d); OT.append(o); IN.append(i)
    d = dict(h=np.frombuffer(H, dtype=np.uint64), mq=np.frombuffer(MQ, dtype=np.uint8), ch=np.frombuffer(CH, dtype=np.uint8),
             p5=np.frombuffer(P5, dtype=np.int32), st=np.frombuffer(ST, dtype=np.uint8))
    if direct:
        d.update(ql=np.frombuffer(QL, dtype=np.uint16), col=np.frombuffer(COL, dtype=np.uint8), de=np.frombuffer(DE, dtype=np.uint8),
                 ot=np.frombuffer(OT, dtype=np.uint8), ind=np.frombuffer(IN, dtype=np.uint8))
    tmp = out + ".tmp.npz"
    np.savez(tmp, **d); os.replace(tmp, out)
    return len(H)
if __name__ == "__main__":
    S, arm, g, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    print(S, arm, g, main(S, arm, g, out), flush=True)
