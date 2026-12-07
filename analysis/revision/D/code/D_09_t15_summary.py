#!/usr/bin/env python3
"""Step 9: aggregate the T15 read fate (work/t15_readfate_*.tsv.gz) into D_t15_read_fate.tsv (counts over genotypes,
no site or library identifiers) and add the T2T state split.
Per pair x genotype class x T2T state (T2T carries GRCh37 ref / alt / other) x allele (GRCh37 ref / alt):
  reads in direct calling BAM, lost (by fate), gained (by fate in the direct full BAM), kept with allele change,
  and the lift status (committed / deferred) of reads present in the lifted calling BAM.
"""
import glob
import numpy as np, pandas as pd
D = '/home/test1/adna_clinical/revision_tracks/D'
out = []
for f in sorted(glob.glob(f'{D}/work/t15_readfate_*.tsv.gz')):
    pair = f.split('t15_readfate_')[1].replace('.tsv.gz', '')
    rf = pd.read_csv(f, sep='\t')
    gt = pd.read_csv(f'{D}/work/t15_gt_{pair}.tsv.gz', sep='\t', usecols=['key', 'sample', 't2t_state', 'vtype'])
    rf = rf.merge(gt, on=['key', 'sample'], how='left')
    rf['t2t'] = rf.t2t_state.where(rf.t2t_state.isin(['T2T_carries_ref', 'T2T_carries_alt']), 'other_or_unknown')
    ngt = rf.groupby(['cls', 't2t']).apply(lambda s: s[['key', 'sample']].drop_duplicates().shape[0])
    for (cls, t2t), s in rf.groupby(['cls', 't2t']):
        base = {'pair': pair, 'class': cls, 't2t_state': t2t, 'n_genotypes_traced': int(ngt.loc[(cls, t2t)])}
        for al in ('ref', 'alt'):
            d = s[s.allele == al]
            nd = d[d.kind.isin(['kept', 'lost'])].n.sum()
            row = {**base, 'allele_GRCh37': al, 'reads_in_direct': int(nd),
                   'kept': int(d[d.kind == 'kept'].n.sum()),
                   'kept_committed': int(d[(d.kind == 'kept') & (d.lift_status == 'committed')].n.sum()),
                   'kept_deferred': int(d[(d.kind == 'kept') & (d.lift_status == 'deferred')].n.sum())}
            for fate in ('not_at_site', 'mapq_below_25', 'dedup_other_representative'):
                row[f'lost_{fate}'] = int(d[(d.kind == 'lost') & (d.fate_or_lifted_allele == fate)].n.sum())
            row['lost_total'] = row['lost_not_at_site'] + row['lost_mapq_below_25'] + row['lost_dedup_other_representative']
            row['pct_lost_excluding_dedup'] = round(100 * (row['lost_not_at_site'] + row['lost_mapq_below_25']) / max(1, nd), 2)
            for fate in ('not_at_site', 'mapq_below_25', 'dedup_other_representative'):
                g = d[(d.kind == 'gained') & (d.fate_or_lifted_allele == fate)]
                row[f'gained_{fate}_in_direct'] = int(g.n.sum())
            row['gained_total'] = int(d[d.kind == 'gained'].n.sum())
            row['gained_committed'] = int(d[(d.kind == 'gained') & (d.lift_status == 'committed')].n.sum())
            row['gained_deferred'] = int(d[(d.kind == 'gained') & (d.lift_status == 'deferred')].n.sum())
            row['kept_allele_changed'] = int(d[(d.kind == 'kept') & (d.fate_or_lifted_allele != al)].n.sum())
            out.append(row)
pd.DataFrame(out).to_csv(f'{D}/D_t15_read_fate.tsv', sep='\t', index=False)
print(pd.DataFrame(out).to_string())
