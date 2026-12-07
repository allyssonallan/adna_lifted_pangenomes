#!/usr/bin/env python3
"""HLA-DQA1 across GRCh38, hs37d5 (GRCh37), CHM13v2.0 and CN1 v1.0.1 (reference sequences only; no reads).
1. GRCh38 window chr6:32,627,000-32,652,000 (HLA-DQA1 MANE transcript ENST00000343139.11 +- ~10 kb) and the HLA-DQA2
   window chr6:32,736,000-32,752,000 are aligned to a chr6 MHC window of each assembly with minimap2 -x asm20 -c
   --cs=long --secondary=no (as in analysis/mhc/mhc_00d_dqa1_site_map.py); the cs string gives a base-level
   GRCh38 -> assembly map.
2. MANE exons/CDS and the nine Table 4 sites are projected through that map; per assembly: CDS sequence, protein,
   differences to GRCh38 (CDS, protein, exon/UTR, whole window), reference base at the nine rsIDs.
3. Paralogue context: each assembly's DQA1 CDS is compared with its own DQA2 CDS (projected the same way).
Outputs in E/dqa1/: dqa1_cds_<asm>.fa, dqa1_protein_<asm>.fa, dqa1_cds_msa.fa (mafft), dqa1_reference_alleles.tsv,
dqa1_cds_differences.tsv, dqa1_region_identity.tsv"""
import subprocess, re, os, sys
E = "/home/test1/adna_clinical/revision_tracks/E"; X = "/home/test1/adna_clinical/leviosam2_experiments/refs"
BIN = "/home/test1/.claude-science/conda/envs/leviosam/bin"
O = f"{E}/dqa1"
REF = {"grch38": f"{X}/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna", "hs37d5": f"{X}/hs37d5/hs37d5.fa",
       "chm13": f"{X}/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa", "cn1": f"{X}/cn1/CN1v1.0.1_maskedY_rCRS.fa"}
WIN = {"hs37d5": ("6", 32550000, 32760000), "chm13": ("chr6", 32400000, 32640000), "cn1": ("chr6", 32630000, 32870000)}
Q = {"DQA1": ("chr6", 32627000, 32652000), "DQA2": ("chr6", 32736000, 32752000)}
SITES = [("rs9272426", 32637412), ("rs3207966", 32637420), ("rs3187964", 32637430), ("rs1047985", 32637439),
         ("rs1047989", 32637480), ("rs1047993", 32637494), ("rs10093", 32641396), ("rs1129765", 32641404), ("rs1142323", 32641415)]
ANC_DER = {"rs9272426": ("A", "G"), "rs3207966": ("G", "A"), "rs3187964": ("G", "C"), "rs1047985": ("G", "A"), "rs1047989": ("C", "A"),
           "rs1047993": ("C", "T"), "rs10093": ("G", "C"), "rs1129765": ("T", "C"), "rs1142323": ("A", "G")}   # from T22
def faidx(fa, c, a, b):   # 0-based half-open
    out = subprocess.run([f"{BIN}/samtools", "faidx", fa, f"{c}:{a+1}-{b}"], capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).upper()
comp = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s.translate(comp)[::-1]
CODON = {}
for i, a in enumerate("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    CODON["TCAG"[i // 16] + "TCAG"[(i // 4) % 4] + "TCAG"[i % 4]] = a
def translate(s): return "".join(CODON.get(s[i:i+3], "X") for i in range(0, len(s) - 2, 3))
def align(qname, asm):
    qc, qa, qb = Q[qname]; tc, ta, tb = WIN[asm]
    qf, tf = f"{O}/tmp_{qname}.fa", f"{O}/tmp_{asm}.fa"
    open(qf, "w").write(f">q\n{faidx(REF['grch38'], qc, qa, qb)}\n"); open(tf, "w").write(f">t\n{faidx(REF[asm], tc, ta, tb)}\n")
    paf = subprocess.run([f"{BIN}/minimap2", "-x", "asm20", "-c", "--cs=long", "--secondary=no", tf, qf], capture_output=True, text=True).stdout
    hits = [l.split("\t") for l in paf.strip().split("\n") if l]
    hits.sort(key=lambda h: -int(h[9]))
    h = hits[0]
    qs, qe, strand, ts, te, nm, bl = int(h[2]), int(h[3]), h[4], int(h[7]), int(h[8]), int(h[9]), int(h[10])
    cs = [t for t in h if t.startswith("cs:Z:")][0][5:]
    # base map q (0-based in window) -> t (0-based in window); strand '-' handled by walking t backwards
    m = {}; q = qs; t = ts if strand == "+" else te - 1; step = 1 if strand == "+" else -1
    nmis = nins = ndel = 0
    for op, val in re.findall(r"([=:*+\-~])([A-Za-z0-9]+)", cs):
        if op == "=":
            for _ in val: m[q] = t; q += 1; t += step
        elif op == "*": m[q] = t; q += 1; t += step; nmis += 1
        elif op == "+": q += len(val); nins += len(val)          # in query only
        elif op == "-": t += step * len(val); ndel += len(val)   # in target only
    return dict(m=m, qa=qa, ta=ta, tc=tc, strand=strand, qcov=(qe - qs) / (qb - qa), mis=nmis, ins=nins, dele=ndel,
                block=bl, matches=int(h[9]), n_hits=len(hits))
def proj(A, pos0):        # GRCh38 0-based -> assembly contig, 0-based (None if not aligned)
    k = pos0 - A["qa"]
    return (A["tc"], A["ta"] + A["m"][k]) if k in A["m"] else None
def cds_seq(A, asm, ivs):
    """concatenate assembly bases at the projected positions of the GRCh38 CDS intervals; gaps written as '-' and
    assembly-only insertions inside the CDS appended (reported separately)."""
    s = []; ins = 0
    for c, a, b in ivs:
        prev = None
        for p in range(a, b):
            x = proj(A, p) if asm != "grch38" else (c, p)
            if x is None: s.append("-"); continue
            if prev is not None and abs(x[1] - prev) > 1:
                ins += abs(x[1] - prev) - 1
                gap = faidx(REF[asm], x[0], min(prev, x[1]) + 1, max(prev, x[1]))
                s.append((gap if A["strand"] == "+" else rc(gap)).lower())
            b0 = faidx(REF[asm], x[0], x[1], x[1] + 1)
            s.append(b0 if (asm == "grch38" or A["strand"] == "+") else rc(b0)); prev = x[1]
    return "".join(s), ins
feat = [l.split() for l in open(f"{O}/grch38_DQA1_MANE_features.bed")]
CDS1 = [(c, int(a), int(b)) for c, a, b, t in feat if t == "CDS"]
EXON1 = [(c, int(a), int(b)) for c, a, b, t in feat if t == "exon"]
CDS2 = [(l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(f"{O}/grch38_DQA2_CDS.bed")]
asms = ["grch38", "hs37d5", "chm13", "cn1"]
AL = {g: {a: align(g, a) for a in asms if a != "grch38"} for g in ("DQA1", "DQA2")}
ident = []; seqs = {}; prots = {}; seqs2 = {}
for a in asms:
    A1 = AL["DQA1"].get(a); A2 = AL["DQA2"].get(a)
    s1, i1 = cds_seq(A1, a, CDS1); s2, i2 = cds_seq(A2, a, CDS2)
    e1, _ = cds_seq(A1, a, EXON1)
    seqs[a] = s1; seqs2[a] = s2; prots[a] = translate(s1.replace("-", "").upper())
    open(f"{O}/dqa1_cds_{a}.fa", "w").write(f">{a}_HLA-DQA1_CDS\n{s1}\n"); open(f"{O}/dqa1_protein_{a}.fa", "w").write(f">{a}_HLA-DQA1\n{prots[a]}\n")
    open(f"{O}/dqa1_exons_{a}.fa", "w").write(f">{a}_HLA-DQA1_exons\n{e1}\n")
    def diff(x, y): return sum(1 for p, q in zip(x.upper(), y.upper()) if p != q)
    row = dict(assembly=a, cds_len_bp=len(s1.replace("-", "")), cds_diff_vs_grch38=diff(s1, seqs["grch38"]),
               cds_insertions_vs_grch38_bp=i1, exon_diff_vs_grch38=diff(e1, cds_seq(None, "grch38", EXON1)[0]) if a != "grch38" else 0,
               protein_aa_diff_vs_grch38=diff(prots[a], prots["grch38"]),
               cds_diff_DQA1_vs_own_DQA2=diff(s1, s2))
    if A1:
        row.update(window_qcov=round(A1["qcov"], 4), window_mismatches=A1["mis"], window_ins_bp=A1["ins"], window_del_bp=A1["dele"],
                   window_block_identity=round(A1["matches"] / A1["block"], 5), strand=A1["strand"])
    ident.append(row)
import csv
with open(f"{O}/dqa1_region_identity.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(ident[1].keys()), delimiter="\t", extrasaction="ignore"); w.writeheader(); [w.writerow(r) for r in ident]
# nine sites
rows = []
for rs, p1 in SITES:
    r = dict(rsid=rs, ancestral=ANC_DER[rs][0], derived=ANC_DER[rs][1])
    for a in asms:
        if a == "grch38": c, p = "chr6", p1 - 1
        else:
            x = proj(AL["DQA1"][a], p1 - 1)
            if x is None: r[f"{a}_pos"] = "NA"; r[f"{a}_base"] = "NA"; continue
            c, p = x
        b = faidx(REF[a], c, p, p + 1)
        if a != "grch38" and AL["DQA1"][a]["strand"] == "-": b = rc(b)
        r[f"{a}_pos"] = f"{c}:{p+1}"; r[f"{a}_base"] = b
        r[f"{a}_carries"] = "ancestral" if b == ANC_DER[rs][0] else ("derived" if b == ANC_DER[rs][1] else "other")
    region = "5'UTR" if p1 - 1 < 32637458 else ("exon1_CDS" if p1 - 1 < 32637540 else ("exon2_CDS" if 32641309 <= p1 - 1 < 32641558 else "other"))
    r["grch38_feature"] = region
    rows.append(r)
with open(f"{O}/dqa1_nine_sites.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); [w.writerow(r) for r in rows]
# CDS differences table (codon-level)
out = []
g = seqs["grch38"]
for a in ("hs37d5", "chm13", "cn1"):
    s = seqs[a]
    for i, (x, y) in enumerate(zip(g, s)):
        if x.upper() != y.upper():
            cod = i // 3; gc = g[cod*3:cod*3+3]; sc = s[cod*3:cod*3+3].upper()
            out.append((a, i + 1, x, y, cod + 1, gc, sc, CODON.get(gc, "X"), CODON.get(sc, "X")))
with open(f"{O}/dqa1_cds_differences.tsv", "w") as f:
    f.write("assembly\tcds_pos_grch38_frame\tgrch38_base\tassembly_base\tcodon_no_incl_signal\tgrch38_codon\tassembly_codon\tgrch38_aa\tassembly_aa\n")
    for r in out: f.write("\t".join(map(str, r)) + "\n")
with open(f"{O}/dqa1_cds_all.fa", "w") as f:
    for a in asms: f.write(f">{a}\n{seqs[a].replace('-', '')}\n")
    for a in asms: f.write(f">{a}_DQA2\n{seqs2[a].replace('-', '')}\n")
subprocess.run(f"{BIN}/mafft --quiet --auto {O}/dqa1_cds_all.fa > {O}/dqa1_cds_msa.fa", shell=True, check=True)
for fn in os.listdir(O):
    if fn.startswith("tmp_"): os.remove(f"{O}/{fn}")
print(open(f"{O}/dqa1_region_identity.tsv").read()); print(open(f"{O}/dqa1_nine_sites.tsv").read())
for a in asms: print(a, prots[a])
# ---- read-reachable context: exons +-100 bp (reads are ~30-100 bp) ----
def ctx_diff(A, a, ivs, flank):
    nd = ngap = nins = 0; tot = 0; where = []
    for c, s0, e0 in ivs:
        prev = None
        for p in range(s0 - flank, e0 + flank):
            tot += 1
            x = proj(A, p)
            if x is None: ngap += 1; prev = None; continue
            if prev is not None and abs(x[1] - prev) > 1: nins += 1
            prev = x[1]
            gb = faidx(REF["grch38"], "chr6", p, p + 1); tb = faidx(REF[a], x[0], x[1], x[1] + 1)
            if A["strand"] == "-": tb = rc(tb)
            if gb != tb: nd += 1; where.append(f"chr6:{p+1}{gb}>{tb}")
    return tot, nd, ngap, nins, where
with open(f"{O}/dqa1_exon_context_differences.tsv", "w") as f:
    f.write("assembly\tflank_bp\tbases_checked\tmismatches_vs_grch38\tgrch38_bases_unaligned\tinsertion_events\tmismatch_positions_grch38\n")
    for a in ("hs37d5", "chm13", "cn1"):
        for fl in (0, 100):
            t, nd, ng, ni, wh = ctx_diff(AL["DQA1"][a], a, EXON1, fl)
            f.write(f"{a}\t{fl}\t{t}\t{nd}\t{ng}\t{ni}\t{','.join(wh) if len(wh) <= 40 else ','.join(wh[:40]) + ',...'}\n")
        for fl in (0, 100):
            t, nd, ng, ni, wh = ctx_diff(AL["DQA2"][a], a, CDS2, fl)
            f.write(f"{a}_DQA2\t{fl}\t{t}\t{nd}\t{ng}\t{ni}\t{','.join(wh) if len(wh) <= 40 else ','.join(wh[:40]) + ',...'}\n")
with open(f"{O}/dqa1_protein_all.fa", "w") as f:
    for a in asms: f.write(f">{a}\n{prots[a]}\n")
subprocess.run(f"{BIN}/mafft --quiet --auto {O}/dqa1_protein_all.fa > {O}/dqa1_protein_msa.fa", shell=True, check=True)
def readfa(p):
    d = {}; n = None
    for l in open(p):
        if l[0] == ">": n = l[1:].strip(); d[n] = ""
        else: d[n] += l.strip()
    return d
pm = readfa(f"{O}/dqa1_protein_msa.fa"); cm = readfa(f"{O}/dqa1_cds_msa.fa")
with open(f"{O}/dqa1_msa_summary.tsv", "w") as f:
    f.write("assembly\tcds_msa_differences_vs_grch38\tprotein_msa_differences_vs_grch38\tcds_msa_differences_vs_own_DQA2\n")
    for a in asms:
        cd = sum(1 for x, y in zip(cm[a], cm["grch38"]) if x != y); pd_ = sum(1 for x, y in zip(pm[a], pm["grch38"]) if x != y)
        d2 = sum(1 for x, y in zip(cm[a], cm[a + "_DQA2"]) if x != y)
        f.write(f"{a}\t{cd}\t{pd_}\t{d2}\n")
print(open(f"{O}/dqa1_exon_context_differences.tsv").read()); print(open(f"{O}/dqa1_msa_summary.tsv").read())
