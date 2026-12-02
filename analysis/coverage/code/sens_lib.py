"""Follow-up part 1: coverage under alternative duplicate rules, one streaming pass per BAM.
Rules computed from the same filtered read set (mapped, primary, MAPQ >= 25; samtools view -F 0x904 -q 25):
  nodedup    all reads
  fragdedup  fragment-level duplicate removal:
               * reads whose fragment end is known (query length != a sequencing read length of the library; all reads of
                 collapsed-pair libraries) are duplicates when unclipped start, unclipped end and strand are identical;
               * full-length reads (query length == sequencing read length: fragment end not observed) are duplicates when
                 unclipped 5' coordinate and strand are identical (the markdup rule); the two classes are never merged;
               * the first record in coordinate order is kept.
  (count only) u5: number of distinct (unclipped 5' coordinate, strand) = reads samtools markdup -r keeps; used as a check.
The same pass writes, for the read names of the PAR/chrY analysis (part 2), the record of each name in this BAM."""
import os, re, json, subprocess, numpy as np, pandas as pd
from cov_common import *
from cov_lib import cigar_blocks, depth_from_blocks, savez_direct, _cig
FULL_LEN = {'Enoque65': (101, 151), 'Brazil2': (), 'Brazil12': (), 'Lindo507': (94,)}      # default (Lindo, SE 100 cycles): (100,); Lindo507: longest read 94 (29.9% of reads)
def full_lengths(lib): return FULL_LEN.get(lib, (100,))
AWK = ("awk -F'\\t' '{nm=\"\";x0=\"\";x1=\"\";lo=\"\";xt=\"\"; for(i=12;i<=NF;i++){t=substr($i,1,5); if(t==\"NM:i:\")nm=substr($i,6); else if(t==\"X0:i:\")x0=substr($i,6); "
       "else if(t==\"X1:i:\")x1=substr($i,6); else if(t==\"LO:Z:\")lo=substr($i,6); else if(t==\"XT:A:\")xt=substr($i,6)} "
       "print $1\"\\t\"$2\"\\t\"$3\"\\t\"$4\"\\t\"$5\"\\t\"$6\"\\t\"length($10)\"\\t\"nm\"\\t\"x0\"\\t\"x1\"\\t\"xt\"\\t\"lo}'")
class Light:
    """bp >=1x, >=3x, >=10x and aligned bases per contig class x region combination."""
    def __init__(self, res):
        self.r = res; self.t = np.zeros((len(CLASSES), len(res.masks), 4), dtype=np.int64); self.maxd = 0
    def add(self, c, depth):
        pos = np.flatnonzero(depth)
        if not len(pos): return
        dv = depth[pos].astype(np.int64); cid = self.r.combo(c)[pos].astype(np.int64); k = contig_class(c); n = len(self.r.masks)
        self.t[k, :, 0] += np.bincount(cid, minlength=n); self.t[k, :, 1] += np.bincount(cid[dv >= 3], minlength=n)
        self.t[k, :, 2] += np.bincount(cid[dv >= 10], minlength=n); self.t[k, :, 3] += np.bincount(cid, weights=dv, minlength=n).astype(np.int64)
        self.maxd = max(self.maxd, int(dv.max()))
def cig_info(cig):
    ops = [(int(n), o) for n, o in _cig.findall(cig)]
    lead = 0; trail = 0
    for n, o in ops:
        if o in 'SH': lead += n
        else: break
    for n, o in reversed(ops):
        if o in 'SH': trail += n
        else: break
    span = sum(n for n, o in ops if o in 'MDN=X'); qlen = sum(n for n, o in ops if o in 'MIS=X')
    return lead, trail, span, qlen
def sens_one(res, lib, arm):
    bam = f'{R}/full/bams/{lib}/{lib}.{ARMS[arm][0]}'; names = f'{W}/scratch/par/names/{lib}.txt'
    out = f'{W}/scratch/sens/{lib}.{arm}.npz'; look = f'{W}/scratch/par/lookup/{lib}.{arm}.tsv'; fifo = f'{W}/scratch/sens/{lib}.{arm}.fifo'
    script = (f"set -euo pipefail; rm -f {fifo}; mkfifo {fifo}; (samtools view -F 0x900 -N {names} {fifo} | {AWK} > {look}.tmp) & P=$!; "
              f"dd if={bam} bs=16M iflag=direct status=none | tee {fifo} | samtools view -F 0x904 -q 25 - | cut -f2,3,4,6; "
              f"wait $P; mv {look}.tmp {look}; rm -f {fifo}")
    p = subprocess.Popen(['bash', '-c', script], stdout=subprocess.PIPE)
    df = pd.read_csv(p.stdout, sep='\t', header=None, names=['flag', 'c', 'pos', 'cig'],
                     dtype={'flag': np.uint16, 'c': 'category', 'pos': np.int32, 'cig': 'category'})
    assert p.wait() == 0, (lib, arm, 'pipeline failed')
    cats = list(df.cig.cat.categories); bl = [cigar_blocks(x) for x in cats]; inf = np.array([cig_info(x) for x in cats], dtype=np.int64).reshape(-1, 4)
    nb = np.array([len(x) for x in bl]); off0 = np.array([x[0][0] for x in bl]); len0 = np.array([x[0][1] for x in bl])
    code = df.cig.cat.codes.values.astype(np.int64); start0 = df.pos.values.astype(np.int64) - 1; rev = ((df.flag.values & 16) > 0).astype(np.int64)
    fl = np.array(full_lengths(lib), dtype=np.int64)
    A = Light(res); B = Light(res); reads_a = np.zeros(len(CLASSES), dtype=np.int64); reads_b = reads_a.copy(); reads_u5 = reads_a.copy()
    qh = np.bincount(inf[code, 3], minlength=400); n_full = 0; n_full_kept = 0
    for c, ix in df.groupby('c', sort=False, observed=True).indices.items():
        L = res.clen[c]; k = contig_class(c); cd = code[ix]; s0 = start0[ix]; rv = rev[ix]; n = len(ix)
        ust = s0 - inf[cd, 0]; uen = s0 + inf[cd, 2] + inf[cd, 1]; ql = inf[cd, 3]
        isfull = np.isin(ql, fl) if len(fl) else np.zeros(n, dtype=bool)
        five = np.where(rv == 1, uen, ust) + 1000
        k5 = (five << 1) | rv
        key = np.where(isfull, k5 | (np.int64(1) << 62), ((ust + 1000) << 34) | ((uen - ust) << 1) | rv)
        _, first = np.unique(key, return_index=True); keep = np.zeros(n, dtype=bool); keep[first] = True
        reads_a[k] += n; reads_b[k] += int(keep.sum()); reads_u5[k] += len(np.unique(k5)); n_full += int(isfull.sum()); n_full_kept += int((isfull & keep).sum())
        bs = s0 + off0[cd]; be = bs + len0[cd]; rid = np.arange(n)
        multi = np.flatnonzero(nb[cd] > 1)
        if len(multi):
            xs = []; xe = []; xr = []
            for j in multi:
                for o, l in bl[cd[j]][1:]:
                    xs.append(s0[j] + o); xe.append(s0[j] + o + l); xr.append(j)
            bs = np.r_[bs, xs]; be = np.r_[be, xe]; rid = np.r_[rid, xr].astype(np.int64)
        assert bs.min() >= 0 and be.max() <= L, (lib, arm, c)
        d = depth_from_blocks(L, bs, be); np.cumsum(d, out=d); A.add(c, d[:L]); del d
        kb = keep[rid]
        d = depth_from_blocks(L, bs[kb], be[kb]); np.cumsum(d, out=d); B.add(c, d[:L]); del d
    savez_direct(out, True, nodedup=A.t, fragdedup=B.t, reads_nodedup=reads_a, reads_fragdedup=reads_b, reads_u5=reads_u5, qlen_hist=qh,
                 n_full=n_full, n_full_kept=n_full_kept, maxd_nodedup=A.maxd, maxd_fragdedup=B.maxd, full_lengths=fl)
    return int(reads_a.sum())
