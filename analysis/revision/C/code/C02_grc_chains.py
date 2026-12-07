#!/usr/bin/env python3
"""Build GRC-to-GRC levioSAM2 chains with the project's contig names (negative-control lifts).

hs37d5 -> grch38 : UCSC hg19ToHg38.over.chain; source (hg19) names -> b37/hs37d5 names with the project rule of
                   scripts/rename_hg19_to_b37.py (chr1->1, chrN_gl000191_random/chrUn_gl000227 -> GL000191.1/GL000227.1);
                   target (hg38) names are already those of the NCBI no-alt analysis set; chains whose target contig
                   is absent from the no-alt set (alt/fix contigs) are dropped.
grch38 -> hs37d5 : UCSC hg38ToHg19.over.chain; source contigs absent from the no-alt set dropped; target renamed
                   hg19 -> b37; targets that do not exist in b37 (hg19 *_hap* haplotypes) dropped.
Both: UCSC chrM chains dropped (hg19 chrM is NC_001807, not rCRS) and replaced by one identity chain
      MT <-> chrM (both rCRS, 16,569 bp, identical sequence checked), plus NC_007605 <-> chrEBV (identical, 171,823 bp)
      -- the same treatment as the CN1 chains (cn1_chain_tools.py addmt). Lengths checked against the .fai files.
Usage: C02_grc_chains.py <hg19ToHg38.chain[.gz]> <hg38ToHg19.chain[.gz]> <outdir>
"""
import sys, re, gzip
R = "/home/test1/adna_clinical/leviosam2_experiments/refs"
FAI37 = f"{R}/hs37d5/hs37d5.fa.fai"
FAI38 = f"{R}/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai"
L37 = {l.split()[0]: int(l.split()[1]) for l in open(FAI37)}
L38 = {l.split()[0]: int(l.split()[1]) for l in open(FAI38)}

def hg19_to_b37(n):
    if n == "chrM": return None
    m = re.fullmatch(r"chr([0-9]+|X|Y)", n)
    if m: return m.group(1)
    m = re.search(r"gl(\d+)", n)
    if m: return f"GL{m.group(1)}.1"
    return None   # hg19 haplotype contigs (chr6_apd_hap1, ...) have no b37 counterpart

def opn(f): return gzip.open(f, "rt") if f.endswith(".gz") else open(f)

def convert(fin, fout, src_map, tgt_map, Ls, Lt, extra):
    keep = False; nin = nout = 0; drop = {}
    cid = 0
    with opn(fin) as f, open(fout, "w") as o:
        for line in f:
            if line.startswith("chain"):
                nin += 1
                p = line.split()
                s, t = src_map(p[2]), tgt_map(p[7])
                keep = s is not None and t is not None
                if keep:
                    assert Ls[s] == int(p[3]), (s, p[3], Ls[s]); assert Lt[t] == int(p[8]), (t, p[8], Lt[t])
                    p[2], p[7] = s, t; nout += 1; cid = max(cid, int(p[12]))
                    o.write(" ".join(p) + "\n")
                else:
                    k = (p[2] if s is None else "") + "|" + (p[7] if t is None else ""); drop[k] = drop.get(k, 0) + 1
            elif keep:
                o.write(line)
        for s, t, L in extra:
            cid += 1
            assert Ls[s] == L and Lt[t] == L
            o.write(f"chain {L*100} {s} {L} + 0 {L} {t} {L} + 0 {L} {cid}\n{L}\n\n")
    print(f"{fin} -> {fout}: {nin} chains in, {nout} kept + {len(extra)} identity chains; dropped (src|tgt): "
          f"{dict(sorted(drop.items(), key=lambda x: -x[1])[:12])} ... total dropped {sum(drop.values())}")

if __name__ == "__main__":
    a, b, out = sys.argv[1:4]
    convert(a, f"{out}/hs37d5-grch38.ucsc.chain", hg19_to_b37, lambda n: n if n in L38 else None, L37, L38,
            [("MT", "chrM", 16569), ("NC_007605", "chrEBV", 171823)])
    convert(b, f"{out}/grch38-hs37d5.ucsc.chain", lambda n: n if n in L38 and n != "chrM" else None, hg19_to_b37, L38, L37,
            [("chrM", "MT", 16569), ("chrEBV", "NC_007605", 171823)])
