#!/usr/bin/env python3
"""Step 10: plots from the aggregate tables (no per-site data). Palette: dataviz reference categorical slots 1-4
(validated: CVD worst adjacent dE 11.8; contrast WARN -> marker shapes and direct labels used, tables provided)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D = '/home/test1/adna_clinical/revision_tracks/D'
COL = ['#257de0', '#f47230', '#00b894', '#f2a600']
MK = ['o', 's', '^', 'D']
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#888888',
                     'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6})
ROUTES = ['hs37d5_direct', 'hs37d5_from_chm13', 'hs37d5_from_cn1', 'grch38_direct', 'grch38_from_chm13', 'grch38_from_cn1',
          'chm13_direct', 'cn1_direct']
CLS = [('all', 'all transversions'), ('t2t_same', 'CHM13 & CN1 carry GRCh37 ref'), ('chm13_alt', 'CHM13 carries GRCh37 alt'),
       ('cn1_alt', 'CN1 carries GRCh37 alt')]
rb = pd.read_csv(f'{D}/refbias_by_route.tsv', sep='\t')
P = rb[rb.library == 'POOLED_primary24']

fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.4))
for ax, met, ttl in ((axs[0], 'alt37_fraction', 'GRCh37-alt read fraction, all covered sites'),
                     (axs[1], 'het_split_alt_fraction', 'GRCh37-alt read fraction, split-read het sites')):
    for k, (c, lab) in enumerate(CLS):
        s = P[(P.metric == met) & (P.site_class == c)].set_index('route').reindex(ROUTES)
        x = np.arange(len(ROUTES)) + (k - 1.5) * 0.18
        ax.errorbar(x, s.estimate, yerr=[s.estimate - s.ci_lo, s.ci_hi - s.estimate], fmt=MK[k], color=COL[k], ms=4,
                    lw=1, capsize=0, label=lab)
    if met == 'het_split_alt_fraction':
        ax.axhline(0.5, color='#555555', lw=0.8, ls='--')
    ax.set_xticks(range(len(ROUTES))); ax.set_xticklabels([r.replace('_', ' ') for r in ROUTES], rotation=45, ha='right')
    ax.set_title(ttl, fontsize=8)
axs[0].legend(frameon=False, fontsize=6.5, loc='best')
axs[0].set_ylabel('pooled 24 libraries (95% CI)')
fig.tight_layout(); fig.savefig(f'{D}/plots/refbias_alt_fraction_by_route.png', dpi=200); plt.close(fig)

rd = pd.read_csv(f'{D}/refbias_route_differences.tsv', sep='\t')
pairs = [('hs37d5_from_chm13', 'hs37d5_direct'), ('hs37d5_from_cn1', 'hs37d5_direct'), ('grch38_from_chm13', 'grch38_direct'),
         ('grch38_from_cn1', 'grch38_direct'), ('chm13_direct', 'hs37d5_direct'), ('cn1_direct', 'hs37d5_direct')]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=False)
for ax, met in zip(axs, ('alt37_fraction', 'het_split_alt_fraction')):
    for k, (c, lab) in enumerate(CLS):
        for i, (a, b) in enumerate(pairs):
            s = rd[(rd.route_a == a) & (rd.route_b == b) & (rd.site_class == c) & (rd.metric == met)]
            lib = s[(s.library_group == 'primary24') & (s.library != 'POOLED_primary24')]
            x = i + (k - 1.5) * 0.18
            if met == 'alt37_fraction':
                ax.scatter(np.full(len(lib), x) + np.random.default_rng(1).uniform(-0.03, 0.03, len(lib)), lib.diff_a_minus_b,
                           s=4, color=COL[k], alpha=0.35, lw=0)
            p = s[s.library == 'POOLED_primary24'].iloc[0]
            ax.errorbar(x, p.diff_a_minus_b, yerr=[[p.diff_a_minus_b - p.ci_lo], [p.ci_hi - p.diff_a_minus_b]], fmt=MK[k],
                        color=COL[k], ms=4, lw=1, label=lab if i == 0 else None)
    ax.axhline(0, color='#555555', lw=0.8)
    ax.set_xticks(range(len(pairs))); ax.set_xticklabels([f'{a}\nminus {b}'.replace('_', ' ') for a, b in pairs], rotation=45, ha='right', fontsize=6)
    ax.set_title(met.replace('_', ' ') + (': route difference' if met == 'alt37_fraction' else ': pooled only'), fontsize=8)
axs[0].legend(frameon=False, fontsize=6)
axs[0].set_ylabel('difference a - b (dots: libraries;\nmarkers: pooled, 95% CI)')
fig.tight_layout(); fig.savefig(f'{D}/plots/refbias_route_differences.png', dpi=200); plt.close(fig)

cc = pd.read_csv(f'{D}/D_pseudohaploid_concordance.tsv', sep='\t')
cp = [('hs37d5_direct', 'hs37d5_from_chm13'), ('hs37d5_direct', 'hs37d5_from_cn1'), ('grch38_direct', 'grch38_from_chm13'),
      ('grch38_direct', 'grch38_from_cn1'), ('chm13_direct', 'hs37d5_from_chm13'), ('cn1_direct', 'hs37d5_from_cn1'),
      ('hs37d5_direct', 'chm13_direct'), ('hs37d5_direct', 'cn1_direct'), ('hs37d5_direct', 'grch38_direct')]
fig, ax = plt.subplots(figsize=(7.2, 3.0))
for k, (c, lab) in enumerate([('all', 'all transversions'), ('t2t_same', 'CHM13 & CN1 carry GRCh37 ref'), ('chm13_alt', 'CHM13 carries GRCh37 alt')]):
    for i, (a, b) in enumerate(cp):
        s = cc[(cc.route_a == a) & (cc.route_b == b) & (cc.site_class == c)]
        lib = s[(s.library_group == 'primary24') & (s.library != 'POOLED_primary24')]
        x = i + (k - 1) * 0.22
        ax.scatter(np.full(len(lib), x), 100 * lib.excess_discordance_over_within_route, s=4, color=COL[k], alpha=0.35, lw=0)
        p = s[s.library == 'POOLED_primary24'].iloc[0]
        ax.errorbar(x, 100 * p.excess_discordance_over_within_route, yerr=[[100 * (p.excess_discordance_over_within_route - p.excess_lo)],
                    [100 * (p.excess_hi - p.excess_discordance_over_within_route)]], fmt=MK[k], color=COL[k], ms=4, lw=1,
                    label=lab if i == 0 else None)
ax.axhline(0, color='#555555', lw=0.8)
ax.set_xticks(range(len(cp))); ax.set_xticklabels([f'{a}\nvs {b}'.replace('_', ' ') for a, b in cp], rotation=45, ha='right', fontsize=6)
ax.set_ylabel('excess pseudo-haploid discordance (%)\nover within-route resampling')
ax.legend(frameon=False, fontsize=6.5)
fig.tight_layout(); fig.savefig(f'{D}/plots/D_pseudohaploid_excess_discordance.png', dpi=200); plt.close(fig)

h = pd.read_csv(f'{D}/D_heterozygosity_by_route.tsv', sep='\t')
h = h[(h.min_depth_all_routes == 10) & h.route.isin(ROUTES)]
fig, ax = plt.subplots(figsize=(7.2, 3.0))
libs = h[(h.library_group == 'primary24') & (h.n_sites >= 1000)].groupby('library').n_sites.first().sort_values().index.tolist()
for i, r in enumerate(ROUTES):
    s = h[(h.route == r)].set_index('library')
    x = np.arange(len(libs) + 1) + (i - 3.5) * 0.09
    v = s.reindex(libs + ['POOLED_primary24'])
    ax.errorbar(x, 100 * v.het_call_fraction, yerr=[100 * (v.het_call_fraction - v.hc_ci_lo), 100 * (v.hc_ci_hi - v.het_call_fraction)],
                fmt=MK[i % 4], color=COL[i // 2 % 4] if i < 6 else '#777777', mfc='white' if i % 2 else None, ms=3, lw=0.8,
                label=r.replace('_', ' '))
ax.set_xticks(range(len(libs) + 1)); ax.set_xticklabels([f'lib{i + 1}' for i in range(len(libs))] + ['pooled'], rotation=90, fontsize=6)
ax.set_ylabel('heterozygous-call fraction (%)\nsites with >= 10 reads in all 8 routes')
ax.legend(frameon=False, fontsize=5.5, ncol=4, loc='upper left'); ax.set_ylim(top=ax.get_ylim()[1] + 1.5)
fig.tight_layout(); fig.savefig(f'{D}/plots/D_heterozygosity_by_route.png', dpi=200); plt.close(fig)

t = pd.read_csv(f'{D}/D_t15_read_fate.tsv', sep='\t')
t = t[t.pair.str.startswith('hs37d5')]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
for ax, pair in zip(axs, sorted(t.pair.unique())):
    s = t[t.pair == pair]
    rows = []
    for cls in ('het_to_hom', 'hom_to_het', 'conc_het'):
        for al in ('ref', 'alt'):
            q = s[(s['class'] == cls) & (s.allele_GRCh37 == al)].sum(numeric_only=True)
            ng = s[(s['class'] == cls) & (s.allele_GRCh37 == 'ref')].n_genotypes_traced.sum()
            rows.append((f'{cls.replace("_", " ")}\n{al} reads', (q.lost_not_at_site + q.lost_mapq_below_25) / max(1, ng),
                         (q.gained_total - q.gained_dedup_other_representative_in_direct) / max(1, ng)))
    x = np.arange(len(rows))
    ax.bar(x - 0.2, [r[1] for r in rows], 0.38, color=COL[0], label='reads lost in the lift')
    ax.bar(x + 0.2, [r[2] for r in rows], 0.38, color=COL[1], label='reads gained in the lift')
    ax.set_xticks(x); ax.set_xticklabels([r[0] for r in rows], fontsize=6)
    ax.set_title(pair.split('__vs__')[1].replace('_', ' ') + ' vs direct', fontsize=8)
axs[0].set_ylabel('reads per genotype (GRCh37 allele)')
axs[0].legend(frameon=False, fontsize=6)
fig.tight_layout(); fig.savefig(f'{D}/plots/D_t15_read_fate.png', dpi=200); plt.close(fig)
print('plots done')
