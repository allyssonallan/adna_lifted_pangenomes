#!/usr/bin/env python3
"""Project the nine Lindo 2016 Table 4 HLA-DQA1 SNP positions from GRCh38 onto CHM13 and CN1 by pairwise alignment
(minimap2 -x asm20 -c) of GRCh38 chr6:32,636,412-32,642,415 (the two SNP clusters +/- 1 kb) to each MHC window."""
import subprocess, re, sys
sites = [l.split() for l in open("dqa1/sites.grch38.bed")]
q0, q1 = min(int(s[1]) for s in sites) - 1000, max(int(s[2]) for s in sites) + 1000
subprocess.run(f"samtools faidx annot/grch38.chr6.fa chr6:{q0 + 1}-{q1} | sed 's/^>.*/>q/' > dqa1/grch38_dqa1.fa", shell=True, check=True)
qseq = "".join(l.strip() for l in open("dqa1/grch38_dqa1.fa") if not l.startswith(">")).upper()
out = open("dqa1/sites.t2t.tsv", "w"); out.write("build\trsid\tchrom\tpos0\tt2t_ref_base\tgrch38_ref_base\taln_strand\taln_block_identity\n")
for b in ("chm13", "cn1"):
    off = int(open(f"pack/{b}/strata/MHC.bed").read().split()[1]) - 1_000_000 - 1
    paf = subprocess.run(f"minimap2 -x asm20 -c --secondary=no -t 4 annot/paralog/{b}.win.fa dqa1/grch38_dqa1.fa 2>/dev/null", shell=True, capture_output=True, text=True).stdout
    alns = [l.split("\t") for l in paf.splitlines()]
    tseq = "".join(l.strip() for l in open(f"annot/paralog/{b}.win.fa") if not l.startswith(">")).upper()
    for s in sites:
        qp = int(s[1]) - q0; hit = None
        for f in alns:
            qs, qe, strand, ts, te = int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8])
            if not (qs <= qp < qe) or strand != "+": continue
            cg = next(x[5:] for x in f[12:] if x.startswith("cg:Z:")); q, t = qs, ts
            for ln, op in re.findall(r"(\d+)([MIDNX=])", cg):
                ln = int(ln)
                if op in "M=X":
                    if q <= qp < q + ln: hit = (t + qp - q, int(f[9]) / int(f[10])); break
                    q += ln; t += ln
                elif op == "I": 
                    if q <= qp < q + ln: break
                    q += ln
                elif op in "DN": t += ln
            if hit: break
        if hit: out.write(f"{b}\t{s[3]}\tchr6\t{hit[0] + off}\t{tseq[hit[0]]}\t{qseq[qp]}\t+\t{hit[1]:.4f}\n")
        else: out.write(f"{b}\t{s[3]}\tchr6\tNA\tNA\t{qseq[qp]}\tNA\tNA\n")
    print(b, [(f[2], f[3], f[4], f[7], f[8], f[9], f[10], f[11]) for f in alns])
out.close(); print(open("dqa1/sites.t2t.tsv").read())
