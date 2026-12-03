#!/usr/bin/env python3
"""Where do the reads behind the CHM13-native paralogue-artefact calls at CFH (GRCh37 1:196716319 and 1:196716337;
every filter-passing call heterozygous) and KRT14 (GRCh37 17:39739599) align when the same libraries are mapped directly
to hs37d5?  Aggregate output only (reads per locus); no per-individual genotype and no clinical annotation.
Reads covering each site are taken from the existing CHM13 calling BAMs (24 primary libraries), split by the allele
they carry, and looked up by name in the full hs37d5 direct BAMs.
Usage: var_35_paralogue_site_read_origin.py <out.tsv> <concurrent scans>
"""
import sys, os, subprocess, re, collections
import pandas as pd, pysam
from concurrent.futures import ThreadPoolExecutor
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
WS = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
out, J = sys.argv[1], int(sys.argv[2])
# CHM13v2.0 coordinates of the three sites; labels give gene and GRCh37 position
SITES = [('CFH GRCh37 1:196716319', 'chr1', 196093610, 'C', 'T'), ('CFH GRCh37 1:196716337', 'chr1', 196093628, 'T', 'C'),
         ('KRT14 GRCh37 17:39739599', 'chr17', 42438937, 'G', 'A')]
LIBS = [l for l in sorted(os.listdir(f'{R}/full/bams')) if not l.startswith('Brazil')]
def one(lib):
    bam = pysam.AlignmentFile(f'{R}/full/vc/chm13/bams/{lib}.bam'); rows = []
    for sid, c, p, ref, alt in SITES:
        for rd in bam.fetch(c, p - 1, p):
            for qp, rp in rd.get_aligned_pairs(matches_only=True):
                if rp == p - 1:
                    b = rd.query_sequence[qp]
                    rows.append((sid, lib, rd.query_name, 'alt' if b == alt else 'ref' if b == ref else 'other')); break
    names = sorted({r[2] for r in rows})
    if not names:
        return []
    nf = f'{out}.{lib}.names'; open(nf, 'w').write('\n'.join(names) + '\n')
    r = subprocess.run(['bash', '-o', 'pipefail', '-c', f"samtools view -@3 -F 0x900 -N {nf} {R}/full/bams/{lib}/{lib}.hs37d5.bam | cut -f1-5"],
                       capture_output=True, text=True, check=True).stdout
    os.remove(nf)
    loc = {l.split('\t')[0]: l.split('\t')[1:5] for l in r.splitlines()}
    return [x + tuple(loc.get(x[2], ['NA', 'NA', '0', '0'])) for x in rows]
with ThreadPoolExecutor(J) as ex:
    rows = [x for rr in ex.map(one, LIBS) for x in rr]
d = pd.DataFrame(rows, columns=['site_id', 'library', 'read', 'allele_on_chm13', 'flag', 'chrom', 'pos', 'mapq'])
d['pos'] = d.pos.astype(int); d['mapq'] = d.mapq.astype(int)
m = d[(d.chrom != '*') & (d.chrom != 'NA')].reset_index(drop=True)
bed = f'{out}.tmp.bed'
m.assign(s=m.pos - 1, i=m.index)[['chrom', 's', 'pos', 'i']].to_csv(bed, sep='\t', header=False, index=False)
g = subprocess.run(f"bedtools intersect -wa -wb -a {bed} -b {WS}/packdir/pack/hs37d5/genes.bed | cut -f4,8", shell=True, capture_output=True, text=True, check=True).stdout
os.remove(bed)
gene = collections.defaultdict(list)
for l in g.splitlines():
    i, n = l.split('\t'); gene[int(i)].append(n.split('|')[0])
d['hs37d5_locus'] = 'unmapped_on_hs37d5'
d.loc[d.chrom == 'NA', 'hs37d5_locus'] = 'not_in_hs37d5_bam'
for i in m.index:
    r = m.loc[i]
    d.loc[(d.library == r.library) & (d.read == r['read']) & (d.site_id == r.site_id), 'hs37d5_locus'] = ';'.join(sorted(set(gene.get(i, ['intergenic']))))
d['hs37d5_mapq'] = d.mapq.map(lambda q: 'mapq_ge25' if q >= 25 else 'mapq_lt25')
a = d.groupby(['site_id', 'allele_on_chm13', 'hs37d5_locus', 'hs37d5_mapq']).agg(n_reads=('read', 'size'), n_libraries=('library', 'nunique')).reset_index()
a['pct_of_allele_reads'] = (100 * a.n_reads / a.groupby(['site_id', 'allele_on_chm13']).n_reads.transform('sum')).round(1)
a = a.rename(columns={'site_id': 'site'})
a.sort_values(['site', 'allele_on_chm13', 'n_reads'], ascending=[True, True, False]).to_csv(out, sep='\t', index=False)
print(a.sort_values(['site', 'allele_on_chm13', 'n_reads'], ascending=[True, True, False]).to_string(index=False))
