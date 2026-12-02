"""Coverage accumulators shared by the per-BAM worker (cov_one.py) and the pooled worker (cov_pool.py)."""
import os, re, io, json, glob, mmap, subprocess, numpy as np, pandas as pd
from cov_common import *

# ---- direct I/O helpers: bulk reads/writes bypass the ZFS ARC (buffered I/O fell to ~1 MB/s when the ARC was full)
def read_direct(path):
    size = os.path.getsize(path); n = max(4096, (size + 4095) // 4096 * 4096)
    buf = mmap.mmap(-1, n); mv = memoryview(buf); off = 0
    fd = os.open(path, os.O_RDONLY | os.O_DIRECT)
    try:
        while off < size:
            k = os.readv(fd, [mv[off:min(n, off + (64 << 20))]])
            if k <= 0: break
            off += k
    finally:
        os.close(fd)
    assert off == size, (path, off, size)
    return np.frombuffer(buf, dtype=np.uint8, count=size)
def load_npy_direct(path):
    raw = read_direct(path); f = io.BytesIO(raw[:4096].tobytes())
    ver = np.lib.format.read_magic(f)
    shape, fortran, dtype = (np.lib.format.read_array_header_1_0 if ver == (1, 0) else np.lib.format.read_array_header_2_0)(f)
    return raw[f.tell():].view(dtype).reshape(shape)
def write_direct(path, data):
    n = max(4096, (len(data) + 4095) // 4096 * 4096); buf = mmap.mmap(-1, n); buf[:len(data)] = data; mv = memoryview(buf); off = 0
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC | os.O_DIRECT, 0o644)
    try:
        while off < n: off += os.write(fd, mv[off:min(n, off + (64 << 20))])
        os.ftruncate(fd, len(data))
    finally:
        os.close(fd)
def savez_direct(path, compressed=False, **arrays):
    b = io.BytesIO(); (np.savez_compressed if compressed else np.savez)(b, **arrays)
    write_direct(path + '.tmp', b.getvalue()); os.replace(path + '.tmp', path)
def loadz_direct(path):
    return np.load(io.BytesIO(read_direct(path).tobytes()))

class Res:
    """Per-build region resources produced by cov_resources.py."""
    def __init__(self, build, read_beds=True):
        self.build = build; d = f'{RES}/{build}'
        m = json.load(open(f'{d}/meta.json'))
        self.bits = m['bits']; self.contigs = m['contigs']; self.clen = m['clen']; self.nonN = m['nonN']
        self.masks = np.load(f'{d}/combo_masks.npy'); self.combo_bp = np.load(f'{d}/combo_bp.npy')
        g = pd.read_csv(f'{d}/gene_cds_merged.tsv', sep='\t', dtype={'c': str, 'name': str})
        self.genes = np.array(sorted(g.name.unique())); gi = {n: i for i, n in enumerate(self.genes)}
        g['gi'] = g.name.map(gi)
        self.gene_bp = np.bincount(g.gi.values, weights=(g.e - g.s).values, minlength=len(self.genes)).astype(np.int64)
        self.gene_iv = {c: (x.s.values, x.e.values, x.gi.values) for c, x in g.groupby('c')}
        cm = pd.read_csv(f'{d}/cmrg_spans.tsv', sep='\t', dtype={'c': str, 'name': str})
        self.cmrg = cm; self.cmrg_iv = {c: (x.s.values, x.e.values, x.index.values) for c, x in cm.groupby('c')}
        self.read_beds = {}
        if read_beds:      # merged, sorted intervals of every pack BED used for read counts
            for grp in ('strata', 'strata_cds'):
                for p in sorted(glob.glob(f'{PACK}/{build}/{grp}/*.bed')):
                    if os.path.getsize(p) == 0: continue
                    b = pd.read_csv(p, sep='\t', header=None, usecols=[0, 1, 2], dtype={0: str})
                    per = {}
                    for c, x in b.groupby(0):
                        s = x[1].values; e = x[2].values
                        o = np.argsort(s, kind='stable'); s = s[o]; e = np.maximum.accumulate(e[o])
                        new = np.r_[True, s[1:] > e[:-1]]           # merge overlapping / book-ended intervals
                        idx = np.flatnonzero(new)
                        per[c] = (s[idx], np.r_[e[idx[1:] - 1], e[-1]])
                    self.read_beds[(grp, os.path.basename(p)[:-4])] = per
            self.read_beds[('extra', 'cmrg_gene_spans')] = {}
            for c, x in cm.groupby('c'):
                s = x.s.values; e = x.e.values; o = np.argsort(s, kind='stable'); s = s[o]; e = np.maximum.accumulate(e[o])
                new = np.r_[True, s[1:] > e[:-1]]; idx = np.flatnonzero(new)
                self.read_beds[('extra', 'cmrg_gene_spans')][c] = (s[idx], np.r_[e[idx[1:] - 1], e[-1]])
        self._combo = {}
    def load_combos(self):
        """Read every per-base combo array once (O_DIRECT); forked workers then share the pages."""
        for c in self.contigs: self._combo[c] = load_npy_direct(f'{RES}/{self.build}/combo/{c}.npy')
    def combo(self, c):
        if c in self._combo: return self._combo[c]
        return load_npy_direct(f'{RES}/{self.build}/combo/{c}.npy')

class Accum:
    def __init__(self, res):
        self.r = res; nC = len(res.masks)
        self.H = np.zeros((len(CLASSES), nC, DMAX), dtype=np.int64)
        self.sumd = np.zeros((len(CLASSES), nC)); self.sumsq = np.zeros((len(CLASSES), nC))
        self.gene = np.zeros((len(res.genes), 4), dtype=np.int64)      # bp>=1, bp>=3, bp>=10, aligned bases
        self.cmrg = np.zeros((len(res.cmrg), 4), dtype=np.int64)
        self.contig = {}; self.maxdepth = 0
    def add_contig(self, c, depth):
        """depth: integer array, one value per reference base of contig c."""
        r = self.r; k = contig_class(c); nC = len(r.masks)
        pos = np.flatnonzero(depth); dv = depth[pos].astype(np.int64)
        row = dict(bp_ge1x=int(len(pos)), bp_ge3x=int((dv >= 3).sum()), bp_ge10x=int((dv >= 10).sum()),
                   aligned_bases=int(dv.sum()), max_depth=int(dv.max()) if len(dv) else 0)
        self.contig[c] = row
        if not len(pos): return
        self.maxdepth = max(self.maxdepth, row['max_depth'])
        cid = r.combo(c)[pos].astype(np.int64)
        self.H[k] += np.bincount(cid * DMAX + np.minimum(dv, DMAX - 1), minlength=nC * DMAX).reshape(nC, DMAX)
        self.sumd[k] += np.bincount(cid, weights=dv, minlength=nC)
        self.sumsq[k] += np.bincount(cid, weights=dv * dv, minlength=nC)
        cs = np.r_[0, np.cumsum(dv)]; p3 = pos[dv >= 3]; p10 = pos[dv >= 10]
        for iv, tab in ((r.gene_iv.get(c), self.gene), (r.cmrg_iv.get(c), self.cmrg)):
            if iv is None: continue
            s, e, gi = iv
            a = np.searchsorted(pos, s); b = np.searchsorted(pos, e)
            np.add.at(tab[:, 0], gi, b - a)
            np.add.at(tab[:, 1], gi, np.searchsorted(p3, e) - np.searchsorted(p3, s))
            np.add.at(tab[:, 2], gi, np.searchsorted(p10, e) - np.searchsorted(p10, s))
            np.add.at(tab[:, 3], gi, cs[b] - cs[a])
    def finalize(self):
        self.H[:, :, 0] = self.r.combo_bp - self.H[:, :, 1:].sum(2)
        assert (self.H[:, :, 0] >= 0).all()
    def save(self, path, **extra):
        k, c, d = np.nonzero(self.H)
        savez_direct(path, True, H_idx=np.c_[k, c, d].astype(np.int32), H_val=self.H[k, c, d], sumd=self.sumd, sumsq=self.sumsq,
                            gene=self.gene, cmrg=self.cmrg, maxdepth=self.maxdepth, dmax=DMAX,
                            contig_json=json.dumps(self.contig), **extra)

_cig = re.compile(r'(\d+)([MIDNSHP=X])')
def cigar_blocks(cig):
    """Aligned (M/=/X) reference blocks of a CIGAR as (offset, length); D and N split blocks and are not counted."""
    out = []; off = 0; bl = 0; st = 0
    for n, op in _cig.findall(cig):
        n = int(n)
        if op in 'M=X':
            if bl == 0: st = off
            bl += n; off += n
        elif op in 'DN':
            if bl: out.append((st, bl)); bl = 0
            off += n
    if bl: out.append((st, bl))
    return out

def depth_from_blocks(L, bs, be, acc=None):
    d = np.bincount(bs, minlength=L + 1).astype(np.int32)
    d -= np.bincount(be, minlength=L + 1).astype(np.int32)
    if acc is not None:
        acc += d; return acc
    return d

def coverage_one(res, lib, arm):
    """Stage b for one library x arm: depth of the deduplicated BAM -> region histograms, gene tables, read counts, blocks."""
    dd = f'{W}/scratch/dedup/{lib}.{arm}.dedup.bam'; st = f'{W}/scratch/dedup/{lib}.{arm}.markdup_stats.txt'
    out = f'{W}/scratch/per_bam/{lib}.{arm}.npz'; blk = f'{W}/scratch/blocks/{lib}.{arm}.npz'
    acc = Accum(res)
    p = subprocess.Popen(f"dd if={dd} bs=4M iflag=direct status=none | samtools view - | cut -f3,4,6", shell=True, stdout=subprocess.PIPE)
    df = pd.read_csv(p.stdout, sep='\t', header=None, names=['c', 'pos', 'cig'], dtype={'c': str, 'pos': np.int64, 'cig': 'category'})
    assert p.wait() == 0
    stats = dict(l.strip().split(': ') for l in open(st) if ': ' in l)
    assert len(df) == int(stats['WRITTEN']), (lib, arm, len(df), stats['WRITTEN'])
    cats = list(df.cig.cat.categories); bl = [cigar_blocks(x) for x in cats]
    nb = np.array([len(x) for x in bl]); off0 = np.array([x[0][0] for x in bl]); len0 = np.array([x[0][1] for x in bl])
    code = df.cig.cat.codes.values; start0 = df.pos.values - 1
    reads = {}; readcount = {}; save = {}
    for c, ix in df.groupby('c', sort=False).indices.items():
        L = res.clen[c]; cd = code[ix]; s0 = start0[ix]
        bs = s0 + off0[cd]; be = bs + len0[cd]; rid = np.arange(len(ix))
        multi = np.flatnonzero(nb[cd] > 1)
        if len(multi):
            xs = []; xe = []; xr = []
            for j in multi:
                for o, l in bl[cd[j]][1:]:
                    xs.append(s0[j] + o); xe.append(s0[j] + o + l); xr.append(j)
            bs = np.r_[bs, xs]; be = np.r_[be, xe]; rid = np.r_[rid, xr]
            o = np.lexsort((bs, rid)); bs = bs[o]; be = be[o]; rid = rid[o]
        assert bs.min() >= 0 and be.max() <= L, (c, int(be.max()), L)
        d = depth_from_blocks(L, bs, be); np.cumsum(d, out=d)
        acc.add_contig(c, d[:L]); del d
        reads[c] = int(len(ix))
        for key, per in res.read_beds.items():
            if c not in per: continue
            rs, re_ = per[c]
            f = np.searchsorted(rs, be, 'left') > np.searchsorted(re_, bs, 'right')
            if f.any():
                rr = rid[f]; n = int(1 + (np.diff(rr) != 0).sum())
                readcount['|'.join(key)] = readcount.get('|'.join(key), 0) + n
        save[c + '|s'] = bs.astype(np.uint32); save[c + '|l'] = (be - bs).astype(np.uint16)
    acc.finalize()
    savez_direct(blk, False, **save)
    acc.save(out, reads_json=json.dumps(reads), readcount_json=json.dumps(readcount), markdup_json=json.dumps(stats), n_dedup=len(df))
    return len(df)
