#!/usr/bin/env python3
"""Step 7. (a) Crosswalk with the existing pairwise CHM13-vs-GRCh37 classes (workbook T18; var_chm13_vs_hs37d5_sites,
primary24; only key and class columns are read). (b) Validation of the two named paralogue artefacts (CFH GRCh37
1:196716319, 1:196716337; KRT14 GRCh37 17:39739599). (c) Plot."""
import sys, os
import pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from F_lib import *

P = pd.read_csv(f'{WORK}/private_sites_full.tsv.gz', sep='\t', dtype={'chrom': str, 'grch37_chrom': str}, low_memory=False)
NAMES = {'grch37': 'GRCh37', 'grch38': 'GRCh38', 'chm13': 'T2T-CHM13', 'cn1': 'T2T-CN1'}

# (a) crosswalk with T18
C = pd.read_csv(f'{VWS}/C/var_chm13_vs_hs37d5_sites.tsv.gz', sep='\t', usecols=['direction', 'key', 'class', 'library_set'])
C = C[(C.library_set == 'primary24')]
rows = []
for d, R in (('CHM13_high_tier_sites', 'chm13'), ('hs37d5_direct_high_tier_sites', 'grch37')):
    c = C[C.direction == d][['key', 'class']]
    m = c.merge(P[P.calling_reference == R][['key', 'paralogue_class', 'screen_verdict']], on='key', how='left')
    m['private_4way'] = m.paralogue_class.notna()
    m['screen_verdict'] = m.screen_verdict.fillna('not_private_4way')
    t = m.groupby(['class', 'screen_verdict']).size().rename('n_sites').reset_index()
    t.insert(0, 'pairwise_direction', d)
    rows.append(t)
X = pd.concat(rows)
X.to_csv(f'{F}/paralogue_crosswalk_T18.tsv', sep='\t', index=False)
print(X[X['class'] == 'paralogue_segdup'].to_string())

# (b) validation loci (named only as paralogue artefacts, gene and GRCh37 position)
V = []
for gname, c, p in (('CFH', '1', 196716319), ('CFH', '1', 196716337), ('KRT14', '17', 39739599)):
    m = P[(P.grch37_chrom == c) & (P.grch37_pos == p)]
    for r in m.itertuples():
        V.append({'gene': gname, 'grch37_position': f'{c}:{p}', 'calling_reference': NAMES[r.calling_reference],
                  'n_libraries_called': r.npass, 'copies_grch37': r.copies_grch37, 'copies_grch38': r.copies_grch38,
                  'copies_chm13': r.copies_chm13, 'copies_cn1': r.copies_cn1, 'paralogue_class': r.paralogue_class,
                  'read_trace': r.read_trace, 'screen_verdict': r.screen_verdict,
                  **{f'lift_{lf}': getattr(r, f'lift_{lf}') for lf in LIFTS}})
pd.DataFrame(V).to_csv(f'{F}/paralogue_validation_CFH_KRT14.tsv', sep='\t', index=False)
print(pd.DataFrame(V).to_string())

# (c) plot
ORDER = ['grch37', 'grch38', 'chm13', 'cn1']
VERD = ['paralogue_artefact', 'absent_sequence_artefact', 'paralogue_reads_not_moved', 'moved_no_paralogue_detected',
        'not_paralogue', 'unresolved']
VLAB = {'paralogue_artefact': 'paralogue artefact', 'absent_sequence_artefact': 'absent-sequence artefact',
        'paralogue_reads_not_moved': 'paralogue, reads not moved', 'moved_no_paralogue_detected': 'reads moved, no paralogue found',
        'not_paralogue': 'not paralogue', 'unresolved': 'unresolved'}
COL = ['#257de0', '#f47230', '#00b894', '#f2a600', '#c9c9c9', '#7a7a7a']
N = P[~P.ref_allele_any]
fig, ax = plt.subplots(1, 3, figsize=(14, 4.6), gridspec_kw={'width_ratios': [1.25, 1, 1]})
# a: verdict counts per reference (reference-allele differences excluded, number given in label)
left = np.zeros(4)
for v, col in zip(VERD, COL):
    vals = np.array([((N.calling_reference == R) & (N.screen_verdict == v)).sum() for R in ORDER])
    ax[0].barh(range(4), vals, left=left, color=col, edgecolor='white', linewidth=1, label=VLAB[v])
    left += vals
ra = [int(((P.calling_reference == R) & P.ref_allele_any).sum()) for R in ORDER]
ax[0].set_yticks(range(4)); ax[0].set_yticklabels([f'{NAMES[R]}\n(+{n:,} ref.-allele)' for R, n in zip(ORDER, ra)])
ax[0].invert_yaxis(); ax[0].set_xlabel('private high-tier sites (reference-allele differences excluded)')
for i, t in enumerate(left):
    ax[0].text(t + 15, i, f'{int(t):,}', va='center', fontsize=8)
ax[0].legend(fontsize=7, frameon=False, loc='upper center', bbox_to_anchor=(0.45, -0.16), ncol=3)
ax[0].set_title('a  Private sites by screen verdict', loc='left', fontsize=10)
# b, c: survival of T2T-private sites in their own lifts, by paralogue class
CLS = ['copy_missing_in_calling_ref', 'sequence_absent_elsewhere', 'extra_copy_in_calling_ref', 'multicopy_all', 'single_copy_all']
CLAB = ['copy missing\nin calling ref', 'absent\nelsewhere', 'extra copy\nin calling ref', 'multicopy\nall', 'single\ncopy']
for k, (R, lifts) in enumerate((('chm13', ['chm13_to_grch37', 'chm13_to_grch38']), ('cn1', ['cn1_to_grch37', 'cn1_to_grch38']))):
    a = ax[k + 1]; g = N[N.calling_reference == R]
    w = 0.38
    for j, (lf, col) in enumerate(zip(lifts, ['#257de0', '#f47230'])):
        frac, lab = [], []
        for cl in CLS:
            s = g[g.paralogue_class == cl]
            n_im = (s[f'lift_{lf}'] != 'no_image').sum(); n_sv = (s[f'lift_{lf}'] == 'survives').sum()
            frac.append(100 * n_sv / n_im if n_im else 0); lab.append(f'{n_sv}/{n_im}')
        x = np.arange(len(CLS)) + (j - 0.5) * w
        a.bar(x, frac, w - 0.04, color=col, label=lf.replace('_to_', ' -> ').replace('grch', 'GRCh').replace('chm13', 'CHM13').replace('cn1', 'CN1'))
        for xi, f, l in zip(x, frac, lab):
            a.text(xi, f + 1, l, ha='center', fontsize=6, rotation=90)
    a.set_xticks(range(len(CLS))); a.set_xticklabels(CLAB, fontsize=7)
    a.set_ylim(0, 100); a.set_ylabel('% surviving the lift (high tier)')
    a.legend(fontsize=7, frameon=False, loc='upper left')
    a.set_title(f'{"bc"[k]}  {NAMES[R]}-private sites in the lifted GRC arms', loc='left', fontsize=10)
for a in ax:
    a.spines[['top', 'right']].set_visible(False)
    a.grid(axis='x' if a is ax[0] else 'y', color='#e6e6e6', linewidth=0.6); a.set_axisbelow(True)
plt.tight_layout()
plt.savefig(f'{F}/paralogue_screen_plot.png', dpi=200); plt.savefig(f'{F}/paralogue_screen_plot.pdf')
print('plot written')
