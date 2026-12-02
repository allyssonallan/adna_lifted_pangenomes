#!/usr/bin/env python3
"""'Ancientise' real modern reads in silico so that they keep the real genome's haplotypes and real sequencing errors.

For every input read (one FASTQ record = one molecule):
  1. fragment length L drawn from the empirical aDNA length distribution (DamageProfiler lgdistribution of the
     profile library), capped at the read length; the fragment is the read PREFIX [0, L) (cycles 1..L, as an aDNA
     molecule shorter than the read length is sequenced from its 5' end);
  2. deamination on the fragment in sequencing orientation: position k from the 5' end C->T with p5[min(k,25)],
     position j from the 3' end G->A with p3[min(j,25)] (DamageProfiler 5pCtoT / 3pGtoA frequencies of the library).
Three outputs with a paired design:
     <out>.none.fq.gz       cut to the USER-like library's lengths, no deamination
     <out>.user.fq.gz       same fragments + USER-like deamination profile
     <out>.untreated.fq.gz  cut to the untreated library's lengths + untreated deamination profile
Base qualities are kept unchanged (a deaminated base keeps its original quality, as in real data).
Usage: [LEVELS=none,user,untreated] 07_ancientise.py <in.fq.gz> <profiles_dir> <out_prefix> <seed>   (writes <out_prefix>.stats.tsv)
"""
import sys, gzip, json, subprocess
import numpy as np
INP, PD, OUT, SEED = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
rng = np.random.default_rng(SEED)
prof = json.load(open(f"{PD}/profiles.json"))
P = {}
for k in ("user", "untreated"):
    v = prof[k]; pr = np.array(v["length_counts"], float)
    P[k] = (np.array(v["lengths"]), pr / pr.sum(), np.array(v["ctot5"]), np.array(v["gtoa3"]))
import os
WANT = os.environ.get("LEVELS", "none,user,untreated").split(",")   # RNG draws are identical whatever is written
outs = {k: subprocess.Popen(f"bgzip -@2 -c > {OUT}.{k}.fq.gz", shell=True, stdin=subprocess.PIPE) for k in ("none", "user", "untreated") if k in WANT}
st = {k: dict(reads=0, bases=0, ct=0, ga=0, c_bases=0, g_bases=0) for k in ("none", "user", "untreated")}
skipped_short = 0

def damage(mat, L, p5, p3):
    W = mat.shape[1]; k = np.arange(W)[None, :]
    inside = k < L[:, None]
    k5 = np.minimum(k, 24); k3 = np.clip(L[:, None] - 1 - k, 0, 24)
    u = rng.random(mat.shape)
    ct = inside & (mat == 67) & (u < p5[k5]); ga = inside & (mat == 71) & (u < p3[k3])
    out = mat.copy(); out[ct] = 84; out[ga] = 65
    return out, int(ct.sum()), int(ga.sum()), int((inside & (mat == 67)).sum()), int((inside & (mat == 71)).sum())

def flush(names, seqs, quals):
    global skipped_short
    n = len(names)
    if not n: return
    rl = np.array([len(s) for s in seqs]); W = int(rl.max())
    mat = np.frombuffer(b"".join(s.ljust(W, b"N") for s in seqs), np.uint8).reshape(n, W)
    L = {k: np.minimum(rng.choice(P[k][0], n, p=P[k][1]), rl) for k in ("user", "untreated")}
    du, a, b, c, g = damage(mat, L["user"], P["user"][2], P["user"][3])
    st["user"]["ct"] += a; st["user"]["ga"] += b; st["user"]["c_bases"] += c; st["user"]["g_bases"] += g
    dt, a, b, c, g = damage(mat, L["untreated"], P["untreated"][2], P["untreated"][3])
    st["untreated"]["ct"] += a; st["untreated"]["ga"] += b; st["untreated"]["c_bases"] += c; st["untreated"]["g_bases"] += g
    raw = mat.tobytes(); bu = du.tobytes(); bt = dt.tobytes()
    for key, big, Lk in (("none", raw, L["user"]), ("user", bu, L["user"]), ("untreated", bt, L["untreated"])):
        if key not in outs: continue
        buf = []; w = outs[key].stdin
        for i in range(n):
            l = int(Lk[i])
            if l < 30:
                if key == "none": skipped_short += 1
                continue
            buf.append(b"@" + names[i] + b"\n" + big[i * W:i * W + l] + b"\n+\n" + quals[i][:l] + b"\n")
            st[key]["reads"] += 1; st[key]["bases"] += l
        w.write(b"".join(buf))

names, seqs, quals = [], [], []
with gzip.open(INP, "rb") as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().rstrip(); f.readline(); q = f.readline().rstrip()
        names.append(h[1:].split()[0]); seqs.append(s); quals.append(q)
        if len(names) == 250_000:
            flush(names, seqs, quals); names, seqs, quals = [], [], []
flush(names, seqs, quals)
for p in outs.values():
    p.stdin.close(); assert p.wait() == 0
with open(f"{OUT}.stats.tsv", "w") as f:
    f.write("level\treads\tbases\tct_applied\tga_applied\tc_bases\tg_bases\treads_lt30_skipped\n")
    for k, v in st.items():
        f.write(f"{k}\t{v['reads']}\t{v['bases']}\t{v['ct']}\t{v['ga']}\t{v['c_bases']}\t{v['g_bases']}\t{skipped_short}\n")
