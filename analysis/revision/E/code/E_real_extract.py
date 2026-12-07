"""Per-read arrays from a leviosam2 lift (same fields/hash as analysis/review_checks/code/extract.py for lifted arms):
committed records: primary, mapped, MAPQ>=25, chr1-22/X/Y -> h, mq, ch, p5, st; deferred: hashes of all read names;
plus counts. Usage: E_real_extract.py <committed.bam> <deferred.bam> <out.npz>"""
import sys, array, hashlib, numpy as np, pysam
CIDX = {c: i+1 for i, c in enumerate([str(i) for i in range(1, 23)] + ["X", "Y"])}
b2 = hashlib.blake2b
def hh(q): return int.from_bytes(b2(q.encode(), digest_size=8).digest(), "little")
H = array.array("Q"); MQ = array.array("B"); CH = array.array("B"); P5 = array.array("i"); ST = array.array("B")
n_comm = n_comm_mapped = n_um = 0
with pysam.AlignmentFile(sys.argv[1], threads=4) as f:
    names = {i: c.replace("chr", "") for i, c in enumerate(f.references)}
    for r in f.fetch(until_eof=True):
        if r.flag & 0x900: continue
        n_comm += 1
        if r.flag & 4: n_um += 1; continue
        n_comm_mapped += 1
        c = names[r.reference_id]
        if c not in CIDX or r.mapping_quality < 25: continue
        rev = 1 if r.flag & 16 else 0
        H.append(hh(r.query_name)); MQ.append(r.mapping_quality); CH.append(CIDX[c]); P5.append(r.reference_end if rev else r.reference_start); ST.append(rev)
D = array.array("Q")
with pysam.AlignmentFile(sys.argv[2], threads=4) as f:
    for r in f.fetch(until_eof=True):
        if r.flag & 0x900: continue
        D.append(hh(r.query_name))
np.savez(sys.argv[3], h=np.frombuffer(H, np.uint64), mq=np.frombuffer(MQ, np.uint8), ch=np.frombuffer(CH, np.uint8),
         p5=np.frombuffer(P5, np.int32), st=np.frombuffer(ST, np.uint8), deferred=np.frombuffer(D, np.uint64),
         counts=np.array([n_comm, n_comm_mapped, n_um, len(D)]))
print("committed", n_comm, "committed_mapped", n_comm_mapped, "unliftable_unmapped", n_um, "deferred", len(D), "conf_committed", len(H))
