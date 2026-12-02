
"""Lindo125 read-level checks: reads confident only after the CN1 lift on chr17 with MAPQ 0 on hs37d5; reads that
the CHM13 lift adds at KRT14 and CFH and where direct hs37d5 mapping places them; ClinVar site-reads versus unique
reads and unique 5' positions. Usage: lindo125_checks.py [sample]"""
import os, sys, pysam, collections, numpy as np
ROOT = os.environ.get("LEVIOSAM2_ADNA_ROOT", ".")
S = sys.argv[1] if len(sys.argv) > 1 else "Lindo125"
F = os.path.join(os.environ.get("BAMS_DIR", os.path.join(ROOT, "full", "bams")), S, S + ".")
def conf(arm, contigs=None):
    d = {}
    with pysam.AlignmentFile(F + arm + ".bam") as f:
        for r in f.fetch(until_eof=True):
            if r.flag & 0x904: continue
            d[r.query_name] = (r.reference_name, r.reference_start, r.mapping_quality)
    return d
H = conf("hs37d5"); C = conf("cn1"); M = conf("chm13"); G = conf("grch38"); L = conf("cn1_to_hs37d5-final"); LC = conf("chm13_to_hs37d5-final")
NUC = {str(i) for i in range(1,23)} | {"X","Y"}; NUC |= {"chr"+c for c in NUC}
ok = lambda v: v is not None and v[2] >= 25 and v[0] in NUC
only = [q for q, v in L.items() if ok(v) and not ok(H.get(q))]
print("only_cn1_to_hs37d5", len(only))
# (a) chr17 reads with MAPQ 0 in hs37d5 (by lifted position on chr17)
c17 = [q for q in only if L[q][0] == "17" and H.get(q) is not None and H[q][2] == 0]
print("chr17 only-lifted with hs37d5 MAPQ=0:", len(c17))
mb = collections.Counter(L[q][1] // 1_000_000 for q in c17); print("by Mb (lifted pos):", sorted(mb.items()))
print("  of these MAPQ=0 in CHM13:", sum(1 for q in c17 if M.get(q) is not None and M[q][2] == 0), " MAPQ=37 in CN1:", sum(1 for q in c17 if C.get(q) is not None and C[q][2] == 37),
      " MAPQ=0 in GRCh38:", sum(1 for q in c17 if G.get(q) is not None and G[q][2] == 0))
print("  hs37d5 direct placement Mb of these:", sorted(collections.Counter((H[q][0], H[q][1] // 1_000_000) for q in c17).items(), key=lambda x: -x[1])[:8])
print("  CN1 placement Mb:", sorted(collections.Counter((C[q][0], C[q][1] // 1_000_000) for q in c17 if q in C).items(), key=lambda x: -x[1])[:8])
print("  CHM13 placement Mb:", sorted(collections.Counter((M[q][0], M[q][1] // 1_000_000) for q in c17 if q in M).items(), key=lambda x: -x[1])[:8])
# (b) KRT14 (hs37d5 chr17:39,738,531-39,743,147) and CFH exon region around chr1:196.71-196.72 Mb in CHM13->hs37d5 lifted BAM
def region_reads(arm, chrom, s, e):
    with pysam.AlignmentFile(F + arm + ".bam") as f:
        return {r.query_name: (r.reference_start, r.mapping_quality) for r in f.fetch(chrom, s, e) if not r.flag & 0x904 and r.mapping_quality >= 25}
for name, (c, s, e) in {"KRT14": ("17", 39738531, 39743147), "CFH_exon22-23": ("1", 196715000, 196717000), "CFH_gene": ("1", 196621008, 196716634)}.items():
    lc = region_reads("chm13_to_hs37d5-final", c, s, e); hd = region_reads("hs37d5", c, s, e); ln = region_reads("cn1_to_hs37d5-final", c, s, e)
    extra = [q for q in lc if q not in hd]
    where = collections.Counter()
    for q in extra:
        v = H.get(q)
        where[("unmapped",) if v is None else (v[0], v[1] // 100000 / 10, "MAPQ>=25" if v[2] >= 25 else ("MAPQ0" if v[2] == 0 else "MAPQ1-24"))] += 1
    print(name, "conf reads: direct", len(hd), "chm13_lift", len(lc), "cn1_lift", len(ln), "| chm13_lift-only:", len(extra), "their hs37d5 direct placement:", sorted(where.items(), key=lambda x: -x[1])[:6])
# (c) ClinVar site-reads vs unique reads (cn1->hs37d5, chm13->hs37d5 and direct), MAPQ>=25
sites = [l.split("\t") for l in open(os.path.join(ROOT, "annot", "clinvar_plp2star_sites.b37.bed"))]
for arm in ("hs37d5", "chm13_to_hs37d5-final", "cn1_to_hs37d5-final"):
    tot = 0; names = set(); keys = set()
    with pysam.AlignmentFile(F + arm + ".bam") as f:
        for c, s, e in sites:
            for r in f.fetch(c, int(s), int(e)):
                if r.flag & 0x904 or r.mapping_quality < 25: continue
                tot += 1; names.add(r.query_name); keys.add((r.reference_name, r.reference_end if r.is_reverse else r.reference_start, r.is_reverse))
    print("ClinVar", arm, "site-reads", tot, "unique reads", len(names), "ratio", round(tot / len(names), 3), "unique 5p positions (molecules)", len(keys), "site-reads per molecule", round(tot / len(keys), 2))
