#!/usr/bin/env python3
"""aDNA single-end read simulator with known origin (levioSAM2 Methods 4.4 analogue for ancient DNA).

Fragments are drawn from a personalised DIPLOID genome (two haplotype FASTAs built with bcftools consensus on
hs37d5; the consensus chain files are the coordinate map back to hs37d5).
For one empirical library profile (fragment lengths, deamination, base qualities; see 02_profiles.py) it writes a
PAIRED design: the same fragments with the same sequencing errors, once without and once with deamination:
   <out>.none.fq.gz      sequencing error only (control)
   <out>.damaged.fq.gz   5' C>T and 3' G>A applied with the empirical position-specific frequencies, then error
   <out>.truth.tsv.gz    read, set, hap, contig (hs37d5), start0, end (hs37d5, 0-based half-open, leftmost base),
                         strand, length, in_insertion, n_ct, n_ga, n_seqerr
Two read sets: 'gw' = fragment start uniform over the diploid genome; 'exome' = fragment covering a uniformly
drawn CDS base (emulates capture). Fragments containing a non-ACGT base are rejected and redrawn.
Deamination model: read (sequencing orientation) position k from the 5' end: C->T with p5[min(k,25)];
position j from the 3' end: G->A with p3[min(j,25)] (DamageProfiler frequencies; flat beyond position 25).
Sequencing error: every base is substituted by a random different base with probability 10^(-Q/10); Q strings are
real quality strings of the same length drawn from the library (so the FASTQ qualities describe the errors).
Usage: 03_adna_sim.py <genome_dir> <sample> <hs37d5.fa> <profiles_dir> <levels: user,untreated> <n_gw> <n_exome>
                      <cds.bed> <out_prefix> <read_tags: one per level> <seed>   (outputs <out_prefix>.<level>.*)
"""
import sys, os, json, gzip, subprocess, glob
import numpy as np

GD, S, REF, PD, LVLS, NGW, NEX, CDS, OUTP, TAGS, SEED = sys.argv[1:12]
LVLS = LVLS.split(","); TAGS = dict(zip(LVLS, TAGS.split(",")))
NGW, NEX, SEED = int(NGW), int(NEX), int(SEED)
LUT = np.full(256, 4, np.uint8)
for i, b in enumerate(b"ACGT"):
    LUT[b] = i; LUT[ord(chr(b).lower())] = i
B = np.frombuffer(b"ACGT", np.uint8)

def read_fa(path, name=None):
    """sequence of one FASTA record as uint8 codes (0-3 ACGT, 4 other)."""
    if name is None:
        raw = open(path, "rb").read()
        raw = raw[raw.index(b"\n") + 1:]
    else:
        raw = subprocess.run(["samtools", "faidx", REF, name], capture_output=True).stdout
        raw = raw[raw.index(b"\n") + 1:]
    a = np.frombuffer(raw, np.uint8)
    return LUT[a[a != 10]]

def read_chain(path, reflen):
    """bcftools consensus chain -> ungapped blocks (ref_start, hap_start, size)."""
    rs, hs, sz = [], [], []
    r = h = 0
    for l in open(path):
        p = l.split()
        if not p: continue
        if p[0] == "chain":
            assert int(p[3]) == reflen, (p, reflen)
            r, h = int(p[5]), int(p[10]); continue
        n = int(p[0]); rs.append(r); hs.append(h); sz.append(n)
        r += n; h += n
        if len(p) == 3:
            r += int(p[1]); h += int(p[2])
    return np.array(rs, np.int64), np.array(hs, np.int64), np.array(sz, np.int64)

fai = [(l.split()[0], int(l.split()[1])) for l in open(REF + ".fai")]
fai = [(c, n) for c, n in fai if c != "NC_007605"]
contigs = []          # (hap, contig, global offset, length, ref_start[], hap_start[], size[])
parts = []; off = 0
for hap in (1, 2):
    for c, n in fai:
        fa = f"{GD}/{S}.chr{c}.h{hap}.fa"
        if os.path.exists(fa):
            seq = read_fa(fa); rs, hs, sz = read_chain(f"{GD}/{S}.chr{c}.h{hap}.chain", n)
            assert hs[-1] + sz[-1] == len(seq) and rs[-1] + sz[-1] == n, (c, hap)
        else:
            seq = read_fa(None, c); rs = hs = np.array([0], np.int64); sz = np.array([n], np.int64)
        contigs.append((hap, c, off, len(seq), rs, hs, sz)); parts.append(seq); off += len(seq)
    print("loaded haplotype", hap, "total bp", off, flush=True)
G = np.concatenate(parts); del parts
OFF = np.array([c[2] for c in contigs]); CLEN = np.array([c[3] for c in contigs]); TOTAL = off

# CDS intervals in haplotype (global) coordinates for the capture-like set
cds = {}
for l in open(CDS):
    p = l.split("\t"); cds.setdefault(p[0], []).append((int(p[1]), int(p[2])))
ex_s, ex_n = [], []
def ref2hap(rs, hs, sz, x):
    i = np.clip(np.searchsorted(rs, x, "right") - 1, 0, len(rs) - 1)
    return hs[i] + np.minimum(x - rs[i], sz[i])
for hap, c, o, n, rs, hs, sz in contigs:
    if c in cds:
        iv = np.array(sorted(cds[c]), np.int64)
        a = ref2hap(rs, hs, sz, iv[:, 0]); b = ref2hap(rs, hs, sz, iv[:, 1] - 1) + 1
        k = b > a
        ex_s.append(o + a[k]); ex_n.append((b - a)[k])
ex_s = np.concatenate(ex_s); ex_n = np.concatenate(ex_n); ex_cum = np.cumsum(ex_n)
print("CDS bp on the diploid genome:", int(ex_cum[-1]), flush=True)

for LVL in LVLS:
    rng = np.random.default_rng(SEED + (0 if LVL == "user" else 1))
    prof = json.load(open(f"{PD}/profiles.json"))[LVL]
    OUT = f"{OUTP}.{LVL}"; TAG = TAGS[LVL]
    Ls = np.array(prof["lengths"]); Lp = np.array(prof["length_counts"], float); Lp /= Lp.sum()
    p5 = np.array(prof["ctot5"]); p3 = np.array(prof["gtoa3"])
    qp = np.load(f"{PD}/qualpool_{LVL}.npz"); qlens = np.array(sorted(int(k) for k in qp.files))

    def draw(L, m, mode):
        """m valid fragments of length L -> global start, code matrix (forward genome strand)."""
        gs_all, mat_all, need = [], [], m
        while need > 0:
            k = int(need * 1.25) + 64
            if mode == "gw":
                g = rng.integers(0, TOTAL, k)
            else:
                u = rng.integers(0, ex_cum[-1], k); i = np.searchsorted(ex_cum, u, "right")
                g = ex_s[i] + (u - (ex_cum[i] - ex_n[i])) - rng.integers(0, L, k)
            ci = np.searchsorted(OFF, g, "right") - 1
            ok = (g >= 0) & (ci >= 0)
            ok &= (g - OFF[np.clip(ci, 0, None)] + L) <= CLEN[np.clip(ci, 0, None)]
            g = g[ok]
            mat = G[g[:, None] + np.arange(L)[None, :]]
            good = (mat < 4).all(axis=1)
            g, mat = g[good][:need], mat[good][:need]
            gs_all.append(g); mat_all.append(mat); need -= len(g)
        return np.concatenate(gs_all), np.concatenate(mat_all)

    rec_none, rec_dam, truth = [], [], []
    for mode, N in (("gw", NGW), ("exome", NEX)):
        counts = rng.multinomial(N, Lp)
        for L, m in zip(Ls, counts):
            if m == 0: continue
            L = int(L)
            g, mat = draw(L, m, mode)
            ci = np.searchsorted(OFF, g, "right") - 1
            x = g - OFF[ci]
            strand = rng.integers(0, 2, m).astype(bool)                 # True = reverse
            rd = mat.copy(); rd[strand] = 3 - rd[strand][:, ::-1]        # read in sequencing orientation
            # sequencing error from real quality strings of this length
            ql = L if L in qlens else int(qlens[qlens >= L].min()) if (qlens >= L).any() else int(qlens.max())
            pool = qp[str(ql)]
            Q = pool[rng.integers(0, len(pool), m)][:, :L]
            if Q.shape[1] < L:
                Q = np.pad(Q, ((0, 0), (0, L - Q.shape[1])), mode="edge")
            err = rng.random((m, L)) < 10 ** (-Q.astype(float) / 10)
            shift = rng.integers(1, 4, (m, L)).astype(np.uint8)
            # deamination
            k5 = np.minimum(np.arange(L), 24); k3 = np.minimum(L - 1 - np.arange(L), 24)
            u = rng.random((m, L))
            ct = (rd == 1) & (u < p5[k5][None, :]); ga = (rd == 2) & (u < p3[k3][None, :])
            dam = rd.copy(); dam[ct] = 3; dam[ga] = 0
            none_e = np.where(err, (rd + shift) % 4, rd); dam_e = np.where(err, (dam + shift) % 4, dam)
            qb = (Q + 33).astype(np.uint8)
            # truth on hs37d5
            r0 = np.empty(m, np.int64); r1 = np.empty(m, np.int64); ins = np.zeros(m, bool)
            for cidx in np.unique(ci):
                hap, c, o, n, rs, hs, sz = contigs[cidx]; k = ci == cidx
                for arr, xx, isstart in ((r0, x[k], True), (r1, x[k] + L - 1, False)):
                    i = np.searchsorted(hs, xx, "right") - 1
                    d = xx - hs[i]; inside = d < sz[i]
                    arr[k] = rs[i] + np.minimum(d, sz[i] - (0 if isstart else 1))
                    if isstart:
                        tmp = ins[k]; tmp[:] = ~inside; ins[k] = tmp
            r1 += 1
            nb = B[none_e]; db = B[dam_e]
            nct = ct.sum(1); nga = ga.sum(1); ne = err.sum(1)
            for j in range(m):
                q = qb[j].tobytes()
                rec_none.append(nb[j].tobytes() + b"\n+\n" + q + b"\n")
                rec_dam.append(db[j].tobytes() + b"\n+\n" + q + b"\n")
            hc = [(contigs[c][0], contigs[c][1]) for c in ci]
            truth.extend(zip([mode] * m, [h for h, _ in hc], [c for _, c in hc], r0.tolist(), r1.tolist(),
                             np.where(strand, "-", "+").tolist(), [L] * m, ins.astype(int).tolist(),
                             nct.tolist(), nga.tolist(), ne.tolist()))
        print(mode, "fragments drawn:", N, flush=True)

    perm = rng.permutation(len(truth))
    def write_fq(path, recs):
        p = subprocess.Popen(f"bgzip -@4 -c > {path}", shell=True, stdin=subprocess.PIPE)
        for i, j in enumerate(perm):
            p.stdin.write(b"@%s_%08d\n" % (TAG.encode(), i) + recs[j])
        p.stdin.close(); assert p.wait() == 0
    write_fq(f"{OUT}.none.fq.gz", rec_none); write_fq(f"{OUT}.damaged.fq.gz", rec_dam)
    with gzip.open(f"{OUT}.truth.tsv.gz", "wt", compresslevel=4) as f:
        f.write("read\tset\thap\tcontig\tstart0\tend\tstrand\tlength\tin_insertion\tn_ct\tn_ga\tn_seqerr\n")
        for i, j in enumerate(perm):
            f.write(f"{TAG}_{i:08d}\t" + "\t".join(map(str, truth[j])) + "\n")
    print("done", len(truth), "reads", flush=True)
