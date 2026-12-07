#!/usr/bin/env python3
"""Step 6. Deliverables: paralogue_screen.tsv (one row per private site: calling reference, GRCh37 position, gene
name, classes, aggregate library count, lift fate; no alleles, no effect/consequence annotation, no per-library data),
summary tables and the plot.

Read-trace class of a site (from step 5; fractions over the alternate-supporting reads traced into each other
reference; the maximum over the other references is used):
  moves_to_second_copy   >= 50% of the reads sit with MAPQ>=25 on another copy of the window (not the image)
  moves_elsewhere        >= 50% sit with MAPQ>=25 away from the image (second copy or elsewhere)
  same_locus_confident   >= 50% sit at the image with MAPQ>=25 on at least one other reference
  low_mapq_or_unplaced   otherwise
  no_reads_traced        no supporting read recovered from the calling BAM
Screen verdict (first rule that applies):
  reference_allele_difference   >= 1 other reference carries the called allele at the image (no read evidence needed)
  paralogue_artefact            paralogue class copy_missing_in_calling_ref / extra_copy_in_calling_ref / multicopy_all
                                and read trace moves_to_second_copy or moves_elsewhere (the CFH and KRT14 pattern)
  absent_sequence_artefact      class sequence_absent_elsewhere and the reads move
  paralogue_reads_not_moved     a paralogue/absent class but the reads do not move confidently
  moved_no_paralogue_detected   single_copy_all but the reads move confidently (homology below the window test)
  not_paralogue                 single_copy_all, reads not moved
  unresolved                    window does not realign to its own reference"""
import sys, os, io
import pandas as pd, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F_lib import *

P = pd.read_csv(f'{WORK}/private_sites.tsv.gz', sep='\t', dtype={'chrom': str})
P['site_id'] = P.calling_reference + '|' + P.key
C = pd.read_csv(f'{WORK}/copies/copies.tsv.gz', sep='\t')
T = pd.read_csv(f'{WORK}/trace/site_trace.tsv.gz', sep='\t')
P = P.merge(C.drop(columns='calling_reference'), on='site_id', how='left')

# ---- GRCh37 position
def g37(r):
    if r.calling_reference == 'grch37':
        return r.chrom, r.pos
    v = r.image_grch37
    if isinstance(v, str) and v:
        c, p, s = v.split(':'); return c, int(p)
    return None, None
xy = [g37(r) for r in P.itertuples()]
P['grch37_chrom'] = [a for a, b in xy]; P['grch37_pos'] = pd.array([b for a, b in xy], dtype='Int64')

# ---- gene names (gene body overlap; protein-coding names preferred), GRCh37 genes, else native genes
def genes(df, c, p, build):
    q = df[[c, p]].dropna().copy(); q['s'] = q[p].astype(int) - 1; q['e'] = q[p].astype(int); q['i'] = q.index
    tmp = f'{WORK}/tmp.genes.{build}.bed'
    q[[c, 's', 'e', 'i']].sort_values([c, 's']).to_csv(tmp, sep='\t', header=False, index=False)
    out = sh(f'bedtools intersect -a {tmp} -b {PACK}/{PACKB[build]}/genes.bed -wa -wb')
    os.remove(tmp)
    if not out:
        return {}
    h = pd.read_csv(io.StringIO(out), sep='\t', header=None, usecols=[3, 7], names=['i', 'g'])
    h['name'] = h.g.str.split('|').str[0]; h['pc'] = h.g.str.endswith('protein_coding')
    res = {}
    for i, g in h.groupby('i'):
        n = g[g.pc].name if g.pc.any() else g.name
        res[i] = ';'.join(sorted(set(n)))
    return res
gene = genes(P, 'grch37_chrom', 'grch37_pos', 'grch37')
P['gene'] = [gene.get(i, '') for i in P.index]
P['gene_source'] = np.where(P.gene != '', 'GRCh37', '')
for R in ['grch38', 'chm13', 'cn1']:
    m = (P.gene == '') & (P.calling_reference == R)
    gn = genes(P[m], 'chrom', 'pos', R)
    for i, n in gn.items():
        P.at[i, 'gene'] = n; P.at[i, 'gene_source'] = f'native_{R}'
P.loc[P.gene == '', 'gene'] = 'intergenic'

# ---- read trace class
fr = T.copy()
fr['moved_copy'] = fr.frac_at_copy_mapq_ge25
fr['moved_conf'] = fr.frac_at_copy_mapq_ge25 + fr.frac_elsewhere_mapq_ge25
agg = fr.groupby('site_id').agg(moved_copy=('moved_copy', 'max'), moved_conf=('moved_conf', 'max'),
                                same_conf=('frac_at_image_mapq_ge25', 'max'), unplaced=('frac_unmapped', 'mean'),
                                n_reads_traced=('n_reads_traced', 'first'))
P = P.merge(agg, left_on='site_id', right_index=True, how='left')
P['read_trace'] = np.select([P.ref_allele_any, P.moved_copy.isna(), P.moved_copy >= 0.5, P.moved_conf >= 0.5, P.same_conf >= 0.5],
                            ['not_traced_reference_allele', 'no_reads_traced', 'moves_to_second_copy', 'moves_elsewhere', 'same_locus_confident'],
                            'low_mapq_or_unplaced')
moved = P.read_trace.isin(['moves_to_second_copy', 'moves_elsewhere'])
para = P.paralogue_class.isin(['copy_missing_in_calling_ref', 'extra_copy_in_calling_ref', 'multicopy_all'])
P['screen_verdict'] = np.select(
    [P.ref_allele_any, para & moved, (P.paralogue_class == 'sequence_absent_elsewhere') & moved,
     para | (P.paralogue_class == 'sequence_absent_elsewhere'), (P.paralogue_class == 'single_copy_all') & moved,
     P.paralogue_class == 'single_copy_all'],
    ['reference_allele_difference', 'paralogue_artefact', 'absent_sequence_artefact', 'paralogue_reads_not_moved',
     'moved_no_paralogue_detected', 'not_paralogue'], 'unresolved')
P['contig_scope'] = np.where(P.chrom.isin(MAIN), 'primary_chromosome', np.where(P.chrom == 'hs37d5', 'hs37d5_decoy', 'other_contig'))
P['variant_type'] = np.where(P.snv, 'SNV', 'indel')
P.to_csv(f'{WORK}/private_sites_full.tsv.gz', sep='\t', index=False)          # work only (alleles kept)

NAMES = {'grch37': 'GRCh37', 'grch38': 'GRCh38', 'chm13': 'T2T-CHM13', 'cn1': 'T2T-CN1'}
# Author constraint: genes are named only as paralogue/technical artefacts (as CFH and KRT14). In the deliverable the
# gene name is kept only for sites with an artefact verdict; every other row carries 'not_named' (decision of the
# second restart, 5 Dec 2026; the work file private_sites_full.tsv.gz keeps the overlap for all sites).
ART = P.screen_verdict.isin(['paralogue_artefact', 'absent_sequence_artefact'])
# Author decision (5 Dec 2026): a gene is named only when it comes from GRCh37 (gene + GRCh37 position); artefacts whose
# name would come from a T2T/GRCh38 native annotation are kept as counts, unnamed.
NAMED = ART & (P.gene_source == 'GRCh37')
out = pd.DataFrame({
    'calling_reference': P.calling_reference.map(NAMES), 'grch37_chrom': P.grch37_chrom, 'grch37_pos': P.grch37_pos,
    'native_chrom': P.chrom, 'native_pos': P.pos, 'contig_scope': P.contig_scope,
    'gene': P.gene.where(NAMED, 'not_named'), 'gene_source': P.gene_source.where(NAMED, ''),
    'variant_type': P.variant_type, 'n_libraries_called': P.npass, 'private_strict': P.private_strict.astype(int),
    'paralogue_class': P.paralogue_class, 'copies_grch37': P.copies_grch37, 'copies_grch38': P.copies_grch38,
    'copies_chm13': P.copies_chm13, 'copies_cn1': P.copies_cn1, 'paralogue_class_id90': P.paralogue_class_id90,
    'reference_allele_difference': P.ref_allele_any.astype(int), 'read_trace': P.read_trace,
    'screen_verdict': P.screen_verdict})
for lf in LIFTS:
    out[f'lift_{lf}'] = P[f'lift_{lf}']
out.sort_values(['calling_reference', 'grch37_chrom', 'grch37_pos', 'native_chrom', 'native_pos']) \
   .to_csv(f'{F}/paralogue_screen.tsv', sep='\t', index=False)

# ---- summaries
rows = []
for ss, PP in (('all_private', P), ('excluding_reference_allele_difference', P[~P.ref_allele_any])):
  for (R, cl), g in PP.groupby(['calling_reference', 'paralogue_class']):
    for lf in LIFTS:
        v = g[f'lift_{lf}'].value_counts()
        rows.append({'site_set': ss, 'calling_reference': NAMES[R], 'paralogue_class': cl, 'lift': lf, 'n_private_sites': len(g),
                     'n_paralogue_artefact': int((g.screen_verdict == 'paralogue_artefact').sum()),
                     'survives_high_tier': int(v.get('survives', 0)), 'single_library_only': int(v.get('single_library', 0)),
                     'lost': int(v.get('lost', 0)), 'no_image_in_lift_build': int(v.get('no_image', 0)),
                     'artefacts_surviving': int(((g.screen_verdict == 'paralogue_artefact') & (g[f'lift_{lf}'] == 'survives')).sum())})
S = pd.DataFrame(rows)
S['pct_survives_of_imaged'] = (100 * S.survives_high_tier / (S.n_private_sites - S.no_image_in_lift_build).replace(0, np.nan)).round(1)
S.to_csv(f'{F}/paralogue_summary_by_reference_class_lift.tsv', sep='\t', index=False)

V = P.groupby(['calling_reference', 'screen_verdict']).size().unstack(fill_value=0)
V['total_private'] = V.sum(axis=1)
V.index = V.index.map(NAMES)
V.to_csv(f'{F}/paralogue_verdict_by_reference.tsv', sep='\t')
V2 = P[P.contig_scope == 'primary_chromosome'].groupby(['calling_reference', 'screen_verdict']).size().unstack(fill_value=0)
V2['total_private'] = V2.sum(axis=1); V2.index = V2.index.map(NAMES)
V2.to_csv(f'{F}/paralogue_verdict_by_reference_primary_chromosomes.tsv', sep='\t')
X = P.groupby(['calling_reference', 'paralogue_class', 'read_trace']).size().rename('n_sites').reset_index()
X['calling_reference'] = X.calling_reference.map(NAMES)
X.to_csv(f'{F}/paralogue_class_by_read_trace.tsv', sep='\t', index=False)
print(V.to_string()); print(V2.to_string())
