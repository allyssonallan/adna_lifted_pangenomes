#!/usr/bin/env python3
"""Build a minimal GFF3 (gene -> mRNA -> exon) for the GRCh38 MHC window +/-1 Mb from the pack BEDs
(GENCODE v35 genes.bed + cds_named.bed) so that Liftoff can project the models onto CN1 / CHM13.
exon features = merged CDS segments of the gene (genes without CDS: one exon = gene span)."""
import sys, collections
pack, out = sys.argv[1], sys.argv[2]
c, s, e = open(f"{pack}/grch38/strata/MHC.bed").read().split()[:3]; s, e = int(s) - 1_000_000, int(e) + 1_000_000
genes = []
for l in open(f"{pack}/grch38/genes.bed"):
    f = l.rstrip("\n").split("\t")
    if f[0] == c and int(f[2]) > s and int(f[1]) < e:
        nm, bt = (f[3].split("|") + [""])[:2]
        genes.append((int(f[1]), int(f[2]), nm, bt))
cds = collections.defaultdict(list)
for l in open(f"{pack}/grch38/cds_named.bed"):
    f = l.rstrip("\n").split("\t")
    if f[0] == c and int(f[2]) > s and int(f[1]) < e:
        cds[f[3]].append((int(f[1]), int(f[2])))
def merge(iv):
    iv = sorted(iv); o = [list(iv[0])]
    for a, b in iv[1:]:
        if a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o
seen = collections.Counter()
with open(out, "w") as fo:
    fo.write("##gff-version 3\n")
    for gs, ge, nm, bt in genes:
        seen[nm] += 1
        gid = nm if seen[nm] == 1 else f"{nm}.dup{seen[nm]}"
        ex = [x for x in merge(cds[nm]) if x[0] >= gs and x[1] <= ge] if nm in cds and seen[nm] == 1 else []
        has = 1 if ex else 0
        if not ex: ex = [[gs, ge]]
        fo.write(f"{c}\tpack\tgene\t{gs+1}\t{ge}\t.\t+\t.\tID={gid};Name={nm};biotype={bt};has_cds={has}\n")
        fo.write(f"{c}\tpack\tmRNA\t{gs+1}\t{ge}\t.\t+\t.\tID={gid}.t;Parent={gid}\n")
        for i, (a, b) in enumerate(ex):
            fo.write(f"{c}\tpack\texon\t{a+1}\t{b}\t.\t+\t.\tID={gid}.e{i};Parent={gid}.t\n")
print(len(genes), "genes;", sum(1 for g in genes if g[2] in cds), "with CDS")
