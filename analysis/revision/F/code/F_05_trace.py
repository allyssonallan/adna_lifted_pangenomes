#!/usr/bin/env python3
"""Step 5. Read tracing of private sites (run under io_slot.sh: one I/O slot, J concurrent readers).

A. For each private site and each primary library with a QC-passing genotype there, the supporting reads are taken from
   the calling BAM of the calling reference (MAPQ>=25, deduplicated, 3-bp clipped; the reads the caller used):
   SNV: reads with the alternate base at the site; indel: reads with an insertion/deletion of the called type starting
   within +-3 bp of the site. Region-restricted (index fetch at the site).
B. The read names are looked up in the FULL unfiltered BAM of each of the other three references (same library; read
   names are identical across references). Only the placed part of each BAM is read (index iterator over every
   contig, samtools view --region-file), primary records only (-F 0x900). A read not found there is unplaced
   (unmapped; the full BAMs hold every read of the library, flagstat total = primary).
   Fate on the other reference O:
     at_image_mapq_ge25 / at_image_mapq_lt25   read overlaps the chain image of the site (+-100 bp)
     at_copy_mapq_ge25 / at_copy_mapq_lt25     read overlaps another copy of the site window on O (minimap2 loci of
                                               step 4 at >=90% identity that do not contain the image)
     elsewhere_mapq_ge25 / elsewhere_mapq_lt25
     unmapped
Outputs: work/trace/reads.tsv.gz (read level, WORK FILE ONLY: carries library names), work/trace/site_trace.tsv.gz
(site level aggregate: number of libraries, reads traced and fate fractions per other reference)."""
import sys, os, re, collections
import pandas as pd, numpy as np, pysam
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F_lib import *

OUT = f'{WORK}/trace'; os.makedirs(OUT, exist_ok=True)
J = int(sys.argv[1]) if len(sys.argv) > 1 else 2
FATES = ['at_image_mapq_ge25', 'at_image_mapq_lt25', 'at_copy_mapq_ge25', 'at_copy_mapq_lt25',
         'elsewhere_mapq_ge25', 'elsewhere_mapq_lt25', 'unmapped']

P = pd.read_csv(f'{WORK}/private_sites.tsv.gz', sep='\t', dtype={'chrom': str})
P['site_id'] = P.calling_reference + '|' + P.key
P = P[~P.ref_allele_any].reset_index(drop=True)      # reference-allele differences need no read evidence: not traced
car = {}
for R in REFS:
    c = pd.read_csv(f'{WORK}/sites/{R}.carriers.tsv.gz', sep='\t')
    car[R] = dict(zip(c.key, c.libs))

# ---- A
todo = collections.defaultdict(list)
for r in P.itertuples():
    for lib in car[r.calling_reference][r.key].split(','):
        todo[(r.calling_reference, lib)].append((r.site_id, r.chrom, r.pos, r.ref, r.alt))


def collect(item):
    (R, lib), sites = item
    bam = pysam.AlignmentFile(CALLBAM[R].format(lib=lib)); rows = []
    for sid, c, p, ref, alt in sites:
        snv = len(ref) == 1 and len(alt) == 1
        want = 1 if len(alt) > len(ref) else 2      # BAM_CINS / BAM_CDEL
        for rd in bam.fetch(c, p - 1, p):
            if snv:
                ok = False
                for qp, rp in rd.get_aligned_pairs(matches_only=True):
                    if rp == p - 1:
                        ok = rd.query_sequence[qp] == alt; break
            else:
                ok = False; rp = rd.reference_start
                for op, ln in rd.cigartuples:
                    if op == want and abs(rp - p) <= 3:
                        ok = True; break
                    if op in (0, 2, 3, 7, 8):
                        rp += ln
            if ok:
                rows.append((sid, R, lib, rd.query_name))
    return rows


with ThreadPoolExecutor(J) as ex:
    A = pd.DataFrame([x for rows in ex.map(collect, todo.items()) for x in rows],
                     columns=['site_id', 'calling_reference', 'library', 'read']).drop_duplicates()
print('A: alt-supporting reads', len(A), 'sites with reads', A.site_id.nunique(), 'of', len(P), flush=True)

# ---- B
regions = {}
for O in REFS:
    f = pysam.FastaFile(FA[O]); fn = f'{OUT}/contigs.{O}.bed'
    with open(fn, 'w') as fo:
        for c, l in zip(f.references, f.lengths):
            fo.write(f'{c}\t0\t{l}\n')
    regions[O] = fn


def scan(item):
    (O, lib), names = item
    nf = f'{OUT}/names.{O}.{lib}.txt'
    open(nf, 'w').write('\n'.join(names) + '\n')
    r = sh(f"samtools view -@2 -F 0x904 -N {nf} --region-file {regions[O]} {FULLBAM[O].format(lib=lib)} | cut -f1-6")
    os.remove(nf); rows = []
    for l in r.splitlines():
        n, fl, c, p, mq, cg = l.split('\t')
        end = int(p) + sum(int(x) for x, o in re.findall(r'(\d+)([MIDNSHP=X])', cg) if o in 'MDN=X') - 1
        rows.append((O, lib, n, c, int(p), end, int(mq)))
    return rows


jobs = {}
for O in REFS:
    sub = A[A.calling_reference != O]
    for lib, g in sub.groupby('library'):
        jobs[(O, lib)] = g.read.unique()
with ThreadPoolExecutor(J) as ex:
    B = pd.DataFrame([x for rows in ex.map(scan, jobs.items()) for x in rows],
                     columns=['other_reference', 'library', 'read', 'o_chrom', 'o_start', 'o_end', 'o_mapq'])
B = B.drop_duplicates(['other_reference', 'library', 'read'])
print('B: placed records found', len(B), flush=True)

# reads x other references
X = A.merge(pd.DataFrame({'other_reference': REFS}), how='cross')
X = X[X.calling_reference != X.other_reference]
X = X.merge(B, on=['other_reference', 'library', 'read'], how='left')

# image and copy loci on O
img = {}
for O in REFS:
    col = f'image_{O}'
    for sid, v in zip(P.site_id, P[col]):
        if isinstance(v, str) and v:
            c, p, s = v.split(':'); img[(sid, O)] = (c, int(p))
L = pd.read_csv(f'{WORK}/copies/copies_loci.tsv.gz', sep='\t', dtype={'contig': str})
L = L[L.min_identity == 0.90]
loci = collections.defaultdict(list)
for sid, a, c, s, e in zip(L.site_id, L.assembly, L.contig, L.start, L.end):
    loci[(sid, a)].append((c, s, e))


def fate(r):
    if pd.isna(r.o_chrom):
        return 'unmapped'
    q = 'mapq_ge25' if r.o_mapq >= 25 else 'mapq_lt25'
    im = img.get((r.site_id, r.other_reference))
    if im and r.o_chrom == im[0] and r.o_start <= im[1] + 100 and r.o_end >= im[1] - 100:
        return 'at_image_' + q
    for c, s, e in loci.get((r.site_id, r.other_reference), []):
        if r.o_chrom == c and r.o_start <= e + 50 and r.o_end >= s - 50:
            if im and im[0] == c and s - 100 <= im[1] <= e + 100:
                continue                       # the image locus itself
            return 'at_copy_' + q
    return 'elsewhere_' + q


X['fate'] = [fate(r) for r in X.itertuples()]
X.to_csv(f'{OUT}/reads.tsv.gz', sep='\t', index=False)          # read level, work only

# ---- site level aggregate
nl = A.groupby('site_id').library.nunique().rename('n_libraries_traced')
nr = A.groupby('site_id').read.size().rename('n_reads_traced')
cnt = X.groupby(['site_id', 'other_reference', 'fate']).size().unstack(fill_value=0).reindex(columns=FATES, fill_value=0)
frac = cnt.div(cnt.sum(axis=1), axis=0)
frac.columns = ['frac_' + c for c in frac.columns]
S = frac.reset_index().merge(nl.reset_index(), on='site_id').merge(nr.reset_index(), on='site_id')
S.to_csv(f'{OUT}/site_trace.tsv.gz', sep='\t', index=False)
print('done', S.site_id.nunique(), 'sites', flush=True)
