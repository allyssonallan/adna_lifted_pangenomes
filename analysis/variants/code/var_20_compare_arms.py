#!/usr/bin/env python3
"""Part B: compare direct vs CHM13-lifted vs CN1-lifted call sets within one coordinate system.

Usage: var_20_compare_arms.py <build: hs37d5|grch38> <outdir>
Reads vc/<arm>/<arm>.genotypes.filtered.tsv.gz (per-genotype QC from var_12_call_arms.py).
Writes (long format: one metric per row) into <outdir>:
  <build>.arm_site_summary.tsv      proxies per arm x library set x tier
  <build>.arm_pairwise.tsv          site sharing + genotype concordance per pair of arms, and the three-way split
  <build>.private_site_proxies.tsv  proxies for shared / private site sets
  <build>.private_site_fate.tsv     what the other arm shows at each private site (from its genotype table)
  <build>.library_arm_metrics.tsv   per-library technical metrics per arm (no genotypes)
  <build>.library_paired_stats.tsv  paired lifted-minus-direct statistics over the 24 primary libraries
  <build>.sites_annotated.tsv.gz    site-level table (no sample identifiers), all arms
  sites_<arm>.vcf.gz                sites-only VCF per arm
Library sets: primary24 = 23 Lindo exomes + Enoque65 (headline); all26 adds Brazil2/Brazil12 (sensitivity arm; this is
the tier definition used in FULL_RUN.md section 3). Tier: high = QC-passing genotype in >=2 libraries of the set.
"""
import sys, os, gzip, io, itertools, collections
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import var_lib as V

build, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
arms = V.ARMS[build]; direct, l13, lcn = arms
short = {direct: 'direct', l13: 'from_chm13', lcn: 'from_cn1'}
LSETS = {'primary24': V.PRIMARY, 'all26': V.LIBS}

G = {a: V.load_gt(f'{V.WS}/vc/{a}/{a}.genotypes.filtered.tsv.gz') for a in arms}
S = {(a, ls): V.site_table(G[a], libs) for a in arms for ls, libs in LSETS.items()}

# ---------------------------------------------------------------- site annotation (union over arms, 26 libraries)
U = pd.concat([S[(a, 'all26')][['key', 'chrom', 'pos', 'ref', 'alt']] for a in arms]).drop_duplicates('key').reset_index(drop=True)
# normalised representation (left-aligned, trimmed) for matching to 1000 Genomes
vcf = f'{out}/{build}.union_sites.vcf'
with open(vcf, 'w') as f:
    f.write('##fileformat=VCFv4.2\n')
    for l in open(V.FA[build] + '.fai'):
        f.write(f'##contig=<ID={l.split()[0]},length={l.split()[1]}>\n')
    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    order = {l.split()[0]: i for i, l in enumerate(open(V.FA[build] + '.fai'))}
    for r in U.assign(o=U.chrom.map(order)).sort_values(['o', 'pos']).itertuples():
        f.write(f'{r.chrom}\t{r.pos}\t{r.key}\t{r.ref}\t{r.alt}\t.\t.\t.\n')
nrm = V.sh(f"bcftools norm -f {V.FA[build]} -c w {vcf} 2> {out}/{build}.norm.log | bcftools query -f '%ID\\t%CHROM:%POS:%REF:%ALT\\n'")
nk = dict(l.split('\t') for l in nrm.splitlines())
U['key_norm'] = U.key.map(nk)
want = set(U.key_norm)
kg = {'hs37d5': f'{V.WS}/res/kg37.keys.tsv.gz', 'grch38': f'{V.WS}/res/kg38.keys.tsv.gz'}[build]
af = {}
with gzip.open(kg, 'rt') as f:
    for l in f:
        p = l.rstrip('\n').split('\t')
        k = f'{p[0]}:{p[1]}:{p[2]}:{p[3]}'
        if k in want:
            af[k] = (p[4], p[5])
U['known_1kg'] = U.key_norm.isin(af).astype(int)
U['af_1kg_all'] = U.key_norm.map(lambda k: af.get(k, ('', ''))[0])
U['af_1kg_amr'] = U.key_norm.map(lambda k: af.get(k, ('', ''))[1])
man = pd.read_csv(f'{V.PACK}/MANIFEST.tsv', sep='\t')
man = man[(man.build == build) & (man.group == 'strata')]
beds = {f'stratum_{n}': f'{V.PACK}/{p}' for n, p in zip(man.name, man.path)}
beds['cmrg_genes'] = f'{V.PACK}/{build}/cmrg_genes.bed'
