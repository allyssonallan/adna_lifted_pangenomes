#!/usr/bin/env python3
"""Step 4: allele counts and pseudo-haploid draws at the 1240K autosomal sites for one route and a list of libraries.

Usage: D_04_pileup.py <route> <nproc> <lib> [<lib> ...]
Reads the calling BAMs of the variant track (primary, MAPQ >= 25, duplicates removed with samtools markdup -s -r,
3 bp soft-clipped at both ends with bamUtil trimBam; the read sets behind table T15). Each BAM is read once, in
coordinate order. A base is counted when it is aligned (M) at the site and has base quality >= 30; MAPQ >= 25 is
re-checked. Per site the counts are kept by allele (GRCh37 reference / GRCh37 alternate, written on the route's
strand), by read-name parity (crc32(qname) & 1; identical for the same read in every route) and, for lifted routes,
by levioSAM2 status (LO:Z:L present = committed lift; absent = deferred and re-aligned to the target).
Two independent pseudo-haploid draws (reservoir sampling of one read among all passing reads, seeds fixed per
route x library x draw) record 0 = reference allele, 1 = alternate allele, 2 = other base.
Output: work/pile/<route>/<lib>.npz  (sid, cnt[n,2 allele,2 parity,2 status] uint16, oth uint16, d1 int8, d2 int8)
These per-site files contain per-library allele counts and stay inside work/ (never reported).
"""
import sys, os, zlib, bisect, random, time
from multiprocessing import Pool
import numpy as np, pysam

D = '/home/test1/adna_clinical/revision_tracks/D'
W = '/home/test1/adna_clinical/revision_tracks/_inputs/ws/133e26f5-3897-4f0d-ac1e-f6a90fe5fed1/vc'
F = '/home/test1/adna_clinical/leviosam2_experiments/full/vc'
ROUTES = {'hs37d5_direct': (f'{W}/hs37d5_direct/bams', 'hs37d5'), 'grch38_direct': (f'{W}/grch38_direct/bams', 'grch38'),
          'chm13_direct': (f'{F}/chm13/bams', 'chm13'), 'cn1_direct': (f'{F}/cn1/bams', 'cn1'),
          'hs37d5_from_chm13': (f'{W}/hs37d5_from_chm13/bams', 'hs37d5'), 'hs37d5_from_cn1': (f'{W}/hs37d5_from_cn1/bams', 'hs37d5'),
          'grch38_from_chm13': (f'{W}/grch38_from_chm13/bams', 'grch38'), 'grch38_from_cn1': (f'{W}/grch38_from_cn1/bams', 'grch38')}
MINBQ, MINMQ = 30, 25


def load_sites(cs):
    S = {}
    for l in open(f'{D}/work/sites_{cs}.tsv'):
        c, p, sid, br, ba = l.split()
        S.setdefault(c, []).append((int(p) - 1, int(sid), br, ba))
    out = {}
    for c, v in S.items():
        v.sort()
        out[c] = ([x[0] for x in v], [x[1] for x in v], [x[2] for x in v], [x[3] for x in v])
    return out


def run(args):
    route, lib = args
    bamdir, cs = ROUTES[route]
    S = load_sites(cs)
    seed = zlib.crc32(f'{route}|{lib}'.encode())
    rng1, rng2 = random.Random(seed * 2 + 1), random.Random(seed * 2 + 2)
    t0 = time.time()
    bam = pysam.AlignmentFile(f'{bamdir}/{lib}.bam')
    cnt, oth, n_seen, d1, d2 = {}, {}, {}, {}, {}
    nreads = 0
    for chrom in bam.references:
        if chrom not in S:
            continue
        pos, sids, brs, bas = S[chrom]
        for r in bam.fetch(chrom):
            nreads += 1
            if r.flag & 0xF04 or r.mapping_quality < MINMQ:
                continue
            s0, e0 = r.reference_start, r.reference_end
            i = bisect.bisect_left(pos, s0)
            if i >= len(pos) or pos[i] >= e0:
                continue
            j = bisect.bisect_left(pos, e0, lo=i)
            want = {pos[k]: k for k in range(i, j)}
            q = r.query_sequence; qq = r.query_qualities
            par = zlib.crc32(r.query_name.encode()) & 1
            stt = 0 if (r.has_tag('LO') or not ('_from_' in route)) else 1
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                k = want.get(rp)
                if k is None or qp < r.query_alignment_start or qp >= r.query_alignment_end:
                    continue
                if qq[qp] < MINBQ:
                    continue
                b = q[qp]
                sid = sids[k]
                a = 0 if b == brs[k] else 1 if b == bas[k] else 2
                if a == 2:
                    oth[sid] = oth.get(sid, 0) + 1
                else:
                    c = cnt.get(sid)
                    if c is None:
                        c = cnt[sid] = np.zeros((2, 2, 2), np.uint16)
                    c[a, par, stt] += 1
                n = n_seen.get(sid, 0) + 1; n_seen[sid] = n
                if rng1.random() < 1.0 / n:
                    d1[sid] = a
                if rng2.random() < 1.0 / n:
                    d2[sid] = a
    sid_arr = np.array(sorted(n_seen), np.int32)
    C = np.zeros((len(sid_arr), 2, 2, 2), np.uint16)
    for ii, s in enumerate(sid_arr):
        if s in cnt:
            C[ii] = cnt[s]
    O = np.array([oth.get(s, 0) for s in sid_arr], np.uint16)
    A1 = np.array([d1[s] for s in sid_arr], np.int8); A2 = np.array([d2[s] for s in sid_arr], np.int8)
    os.makedirs(f'{D}/work/pile/{route}', exist_ok=True)
    tmp = f'{D}/work/pile/{route}/{lib}.partial.npz'
    np.savez_compressed(tmp, sid=sid_arr, cnt=C, oth=O, d1=A1, d2=A2)
    os.replace(tmp, f'{D}/work/pile/{route}/{lib}.npz')     # atomic: a .npz exists only when complete
    return f'{route}\t{lib}\treads={nreads}\tsites={len(sid_arr)}\tsec={time.time() - t0:.0f}'


if __name__ == '__main__':
    routes = sys.argv[1].split(','); npr = int(sys.argv[2]); libs = sys.argv[3:]
    jobs = [(ro, l) for ro in routes for l in libs if not os.path.exists(f'{D}/work/pile/{ro}/{l}.npz')]
    with Pool(npr) as p:
        for msg in p.imap_unordered(run, jobs):
            print(msg, flush=True)
