#!/usr/bin/env python
"""Sex-assignment metrics per library x arm from the deduplicated MAPQ>=25 read counts per contig (out/cov_contigs.tsv, samtools markdup -r).
Project rule (12_call_variants.py): R_y = (chrY reads / chrY length) / (autosomal reads / autosomal length), full contig lengths;
M if R_y >= 0.03, F if R_y <= 0.003, otherwise ambiguous. Writes out/cov_sex_metrics_by_arm.tsv."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
c = pd.read_csv(f'{W}/out/cov_contigs.tsv', sep='\t'); c = c[~c.library.str.startswith('POOLED')]
def call(ry): return 'M' if ry >= 0.03 else ('F' if ry <= 0.003 else 'ambiguous')
rows = []
for (lib, arm), x in c.groupby(['library', 'arm'], sort=False):
    a = x[x.contig_class == 'autosomes']; X = x[x.contig_class == 'chrX'].iloc[0]; Y = x[x.contig_class == 'chrY'].iloc[0]
    na = a.reads_dedup.sum(); la = a.contig_bp.sum(); lan = a.contig_nonN_bp.sum()
    ry = (Y.reads_dedup / Y.contig_bp) / (na / la); rx = (X.reads_dedup / X.contig_bp) / (na / la)
    rows.append(dict(library=lib, library_group=x.library_group.iloc[0], analysis_set=x.analysis_set.iloc[0], arm=arm, arm_kind=x.arm_kind.iloc[0], coord_build=x.coord_build.iloc[0],
                     reads_autosomes=int(na), reads_chrX=int(X.reads_dedup), reads_chrY=int(Y.reads_dedup), chrY_bp=int(Y.contig_bp), chrY_nonN_bp=int(Y.contig_nonN_bp),
                     y_over_x_plus_y=Y.reads_dedup / (X.reads_dedup + Y.reads_dedup), y_over_autosome_reads=Y.reads_dedup / na,
                     R_x_density_ratio=rx, R_y_density_ratio=ry, R_y_density_ratio_nonN_lengths=(Y.reads_dedup / Y.contig_nonN_bp) / (na / lan), sex_call_project_rule=call(ry)))
d = pd.DataFrame(rows)
ref = {'hs37d5': 'hs37d5', 'chm13_to_hs37d5': 'hs37d5', 'cn1_to_hs37d5': 'hs37d5', 'grch38': 'grch38', 'chm13_to_grch38': 'grch38', 'cn1_to_grch38': 'grch38', 'chm13': 'chm13', 'cn1': 'cn1'}
k = d.set_index(['library', 'arm'])
d['direct_arm_same_build'] = d.arm.map(ref)
d['R_y_direct_same_build'] = [k.loc[(l, ref[a]), 'R_y_density_ratio'] for l, a in zip(d.library, d.arm)]
d['sex_call_direct_same_build'] = [k.loc[(l, ref[a]), 'sex_call_project_rule'] for l, a in zip(d.library, d.arm)]
d['R_y_rel_change_vs_direct_pct'] = 100 * (d.R_y_density_ratio / d.R_y_direct_same_build - 1)
d['sex_call_changes_vs_direct'] = d.sex_call_project_rule != d.sex_call_direct_same_build
d['sex_call_cn1_direct'] = [k.loc[(l, 'cn1'), 'sex_call_project_rule'] for l in d.library]
d['sex_call_differs_from_cn1_direct'] = d.sex_call_project_rule != d.sex_call_cn1_direct
d.to_csv(f'{W}/out/cov_sex_metrics_by_arm.tsv', sep='\t', index=False, float_format='%.8g')
p = d.pivot(index='library', columns='arm', values='sex_call_project_rule')[list(ARMS)]
print(p.to_string())
print('calls changing lifted vs direct same build:'); print(d[d.sex_call_changes_vs_direct][['library', 'arm', 'R_y_density_ratio', 'R_y_direct_same_build', 'sex_call_project_rule', 'sex_call_direct_same_build']].to_string())
print(d[d.arm_kind == 'lifted'].groupby('arm').R_y_rel_change_vs_direct_pct.describe()[['min', '50%', 'max']].to_string())
q = pd.read_csv(f'{R}/results/adna_qc/sex_calls.tsv', sep='\t', header=None, names=['library', 'rx', 'ry', 'sex']).set_index('library')
m = d[d.arm == 'cn1'].set_index('library'); print('cn1 direct call == existing sex_calls.tsv:', int((m.sex_call_project_rule == q.sex.reindex(m.index)).sum()), 'of', len(m))
print(pd.concat([m.R_y_density_ratio.round(4), q.ry.reindex(m.index), m.sex_call_project_rule, q.sex.reindex(m.index)], axis=1)[m.sex_call_project_rule != q.sex.reindex(m.index)].to_string())
