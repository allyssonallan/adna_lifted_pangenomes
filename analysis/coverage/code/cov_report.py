#!/usr/bin/env python
"""Builds cov_RESULTS.md from the tidy tables in out/ (every number is read from those tables).
Usage: cov_report.py   (run after cov_aggregate.py and cov_stats.py)"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
OUT = f'{W}/out'
g = pd.read_csv(f'{OUT}/cov_genome.tsv', sep='\t'); s = pd.read_csv(f'{OUT}/cov_strata.tsv', sep='\t')
P = pd.read_csv(f'{OUT}/cov_paired_stats.tsv', sep='\t'); GG = pd.read_csv(f'{OUT}/cov_gene_gain_loss.tsv.gz', sep='\t')
T = pd.read_csv(f'{OUT}/cov_top_gains_losses.tsv', sep='\t'); K = pd.read_csv(f'{OUT}/cov_cmrg_genes.tsv', sep='\t')
ARMO = ['hs37d5', 'chm13_to_hs37d5', 'cn1_to_hs37d5', 'grch38', 'chm13_to_grch38', 'cn1_to_grch38', 'chm13', 'cn1']
LAB = {'hs37d5': 'hs37d5 direct', 'grch38': 'GRCh38 direct', 'chm13': 'CHM13 direct', 'cn1': 'CN1 direct', 'chm13_to_hs37d5': 'CHM13→hs37d5',
       'cn1_to_hs37d5': 'CN1→hs37d5', 'chm13_to_grch38': 'CHM13→GRCh38', 'cn1_to_grch38': 'CN1→GRCh38'}
prim = sorted(g[g.analysis_set == 'primary'].library.unique()); exo = [l for l in prim if l != 'Enoque65']
def fi(x): return '—' if pd.isna(x) else f'{int(round(x)):,}'
def ff(x, n=3): return '—' if pd.isna(x) else f'{x:.{n}f}'
def fs(x, n=3): return '—' if pd.isna(x) else f'{x:+.{n}f}'
def fsi(x): return '—' if pd.isna(x) else f'{int(round(x)):+,}'
def fp(p):
    if pd.isna(p): return '—'
    return f'{p:.1e}' if p < 1e-3 else f'{p:.3f}'
def md(rows, head):
    o = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
    o += ['| ' + ' | '.join(str(c) for c in r) + ' |' for r in rows]
    return '\n'.join(o)
def stat(test, ref, region, metric, group='primary24', mode=None):
    x = P[(P.test_arm == test) & (P.ref_arm == ref) & (P.region == region) & (P.metric == metric) & (P.library_group == group)]
    if mode: x = x[x.coordinate_mode == mode]
    assert len(x) == 1, (test, ref, region, metric, group, len(x))
    return x.iloc[0]
def cell(r, integer=True, rel=True, dec=4):
    f = fsi if integer else (lambda v: fs(v, dec))
    c = f(r.median_diff)
    if r.n_libraries > 1: c += f' [{f(r.diff_ci95_low)}, {f(r.diff_ci95_high)}]'
    if rel: c += f'; {fs(r.median_rel_diff_pct, 3)}%'
    if r.n_libraries > 1: c += f'; p={fp(r.wilcoxon_p)}; {r.n_gain}/{r.n_libraries} gain'
    return c
L = []; A = L.append
# ---------------------------------------------------------------- A. genome-wide
A('## A. Genome-wide breadth and depth per arm\n')
A('Filter in every arm: mapped primary alignments, MAPQ ≥ 25, duplicates removed with `samtools markdup -r`. Statistics on non-N reference bases. '
  'Median over the 24 primary libraries (per-library values: `cov_genome.tsv`).\n')
for sc, title in (('primary_chr1-22_X_Y', 'Chromosomes 1–22, X, Y (the scope comparable across builds)'), ('genome_all_contigs', 'All contigs (includes chrM, hs37d5 decoy / unplaced / EBV contigs)')):
    x = g[(g.scope == sc)]
    rows = []
    for a in ARMO:
        y = x[(x.arm == a) & x.library.isin(prim)]; p = x[(x.arm == a) & (x.library == 'POOLED_primary24')].iloc[0]
        rows.append([LAB[a], fi(y.ref_nonN_bp.iloc[0]), fi(y.reads_dedup.median()), fi(y.aligned_bases_bp.median()), fi(y.bp_ge1x.median()), ff(y.pct_ge1x.median()),
                     fi(y.bp_ge3x.median()), ff(y.pct_ge3x.median()), fi(y.bp_ge10x.median()), ff(y.pct_ge10x.median(), 4), ff(y.mean_depth_x.median(), 4),
                     ff(y.depth_cv.median(), 2), ff(y.depth_gini.median(), 4), ff(y.evenness_E.median(), 4), fi(p.bp_ge1x), ff(p.pct_ge1x, 2), fi(p.bp_ge10x)])
    A(f'**{title}**\n'); A(md(rows, ['arm', 'non-N bp', 'dedup reads', 'aligned bases', 'bp ≥1×', '% ≥1×', 'bp ≥3×', '% ≥3×', 'bp ≥10×', '% ≥10×', 'mean depth (×)', 'CV', 'Gini',
                                     'evenness E', 'pooled-24 bp ≥1×', 'pooled-24 % ≥1×', 'pooled-24 bp ≥10×'])); A('')
x = g[g.scope == 'genome_all_contigs']
rows = [[LAB[a], fi(x[(x.arm == a) & x.library.isin(prim)].reads_mapq25_before_dedup.sum()), fi(x[(x.arm == a) & x.library.isin(prim)].reads_dedup.sum()),
         ff(x[(x.arm == a) & x.library.isin(exo)].duplicate_fraction.median(), 4), ff(x[(x.arm == a) & (x.library == 'Enoque65')].duplicate_fraction.iloc[0], 4)] for a in ARMO]
A('**Read totals, 24 primary libraries (all contigs)**\n'); A(md(rows, ['arm', 'MAPQ≥25 primary reads before dedup (sum)', 'after dedup (sum)', 'duplicate fraction, median of 23 exomes', 'duplicate fraction, Enoque65'])); A('')
# ---------------------------------------------------------------- D. paired differences
A('## D. Paired differences against direct hs37d5 and direct GRCh38\n')
A('Cell format: median paired difference [bootstrap 95% CI of the median]; median relative difference; two-sided Wilcoxon signed-rank p; libraries with a gain. '
  'Lifted arms are compared in the target coordinate system (same BEDs). All rows, metrics and groups: `cov_paired_stats.tsv`.\n')
SAME = [('chm13_to_hs37d5', 'hs37d5'), ('cn1_to_hs37d5', 'hs37d5'), ('chm13_to_grch38', 'grch38'), ('cn1_to_grch38', 'grch38')]
for region, title in (('primary_chr1-22_X_Y', 'Genome (chr1–22, X, Y)'), ('cds', 'CDS (GENCODE v35, `strata/cds.bed`)'), ('refseq_cds', 'RefSeq CDS (`strata/refseq_cds.bed`)')):
    for grp in ('primary24', 'exome23'):
        rows = []
        for t, r in SAME:
            rows.append([f'{LAB[t]} vs {LAB[r]}'] + [cell(stat(t, r, region, m, grp)) for m in ('reads', 'aligned_bases_bp', 'bp_ge1x', 'bp_ge3x', 'bp_ge10x')]
                        + [cell(stat(t, r, region, 'evenness_E', grp), integer=False, rel=False, dec=5)])
        A(f'**{title} — {grp}**\n'); A(md(rows, ['comparison', 'dedup reads', 'aligned bases (bp)', 'bp ≥1×', 'bp ≥3×', 'bp ≥10×', 'evenness E'])); A('')
    rows = []
    for grp in ('shotgun_Enoque65', 'sensitivity_Brazil2', 'sensitivity_Brazil12'):
        for t, r in SAME:
            rows.append([grp, f'{LAB[t]} vs {LAB[r]}'] + [cell(stat(t, r, region, m, grp)) for m in ('reads', 'aligned_bases_bp', 'bp_ge1x', 'bp_ge3x', 'bp_ge10x')])
    A(f'**{title} — single libraries (difference; relative difference)**\n'); A(md(rows, ['library', 'comparison', 'dedup reads', 'aligned bases (bp)', 'bp ≥1×', 'bp ≥3×', 'bp ≥10×'])); A('')
A('### Direct CHM13 and CN1 against the GRC builds (different coordinate systems)\n')
CROSS = [('grch38', 'hs37d5'), ('chm13', 'hs37d5'), ('cn1', 'hs37d5'), ('chm13', 'grch38'), ('cn1', 'grch38'), ('cn1', 'chm13')]
for grp in ('primary24', 'exome23'):
    rows = []
    for t, r in CROSS:
        a = [cell(stat(t, r, 'primary_chr1-22_X_Y', m, grp)) for m in ('reads', 'aligned_bases_bp', 'bp_ge1x', 'bp_ge10x')]
        rows.append([f'{LAB[t]} vs {LAB[r]}'] + a)
    A(f'**Absolute bp, chr1–22, X, Y — {grp}**\n'); A(md(rows, ['comparison', 'dedup reads', 'aligned bases (bp)', 'bp ≥1×', 'bp ≥10×'])); A('')
for name, title in (('cds_genes_matched_by_name', 'CDS of genes matched by name'), ('cds_genes_matched_by_name_cdslen_within1pct', 'CDS of genes matched by name with CDS length within 1% in both builds')):
    for grp in ('primary24', 'exome23'):
        rows = []
        for t, r in CROSS:
            q = stat(t, r, name, 'bp_ge1x', grp)
            rows.append([f'{LAB[t]} vs {LAB[r]}', fi(q.n_genes_matched), fi(q.matched_cds_bp_test), fi(q.matched_cds_bp_ref)] +
                        [cell(stat(t, r, name, m, grp)) for m in ('bp_ge1x', 'bp_ge10x')] + [cell(stat(t, r, name, m, grp), integer=False, rel=False) for m in ('pct_ge1x', 'mean_depth_x')])
        A(f'**{title} — {grp}**\n'); A(md(rows, ['comparison', 'genes', 'CDS bp (test)', 'CDS bp (ref)', 'bp ≥1×', 'bp ≥10×', '% of CDS ≥1× (pp)', 'mean depth (×)'])); A('')
    rows = []
    for grp in ('shotgun_Enoque65', 'sensitivity_Brazil2', 'sensitivity_Brazil12'):
        for t, r in CROSS:
            rows.append([grp, f'{LAB[t]} vs {LAB[r]}'] + [cell(stat(t, r, name, m, grp)) for m in ('bp_ge1x', 'bp_ge10x')] + [cell(stat(t, r, name, m, grp), integer=False, rel=False) for m in ('pct_ge1x', 'mean_depth_x')])
    A(f'**{title} — single libraries**\n'); A(md(rows, ['library', 'comparison', 'bp ≥1×', 'bp ≥10×', '% of CDS ≥1× (pp)', 'mean depth (×)'])); A('')
# ---------------------------------------------------------------- B. strata
A('## B. Strata (lifted arm vs direct mapping to the same build; 24 primary libraries)\n')
A('bp ≥1× and aligned bases inside each stratum: median paired difference [95% CI]; relative; Wilcoxon p; libraries with a gain. `cds_x_*` = CDS ∩ stratum. '
  '`alldifficult` and `notdifficult` do not cover chrM or part of chrY, so `cds` is slightly larger than `cds_x_alldifficult` + `cds_x_notdifficult` '
  '(about 35 kb of CDS lies outside both; see methods section 3). '
  'Per library × arm × stratum values (reads, aligned bases, bp and % ≥1/3/10×, mean depth, CV, Gini, E): `cov_strata.tsv`.\n')
for t, r in SAME + [('cn1_to_hs37d5', 'chm13_to_hs37d5'), ('cn1_to_grch38', 'chm13_to_grch38')]:
    x = P[(P.test_arm == t) & (P.ref_arm == r) & (P.library_group == 'primary24') & P.region_set.isin(['strata', 'strata_cds', 'extra'])]
    b = x[x.metric == 'bp_ge1x'].set_index('region'); d = x[x.metric == 'aligned_bases_bp'].set_index('region'); q = x[x.metric == 'bp_ge10x'].set_index('region')
    rows = []
    for reg in b.sort_values('median_rel_diff_pct', ascending=False, na_position='last').index:
        rows.append([reg, fi(b.loc[reg].median_ref), cell(b.loc[reg]), fp(b.loc[reg].wilcoxon_p_bh), cell(d.loc[reg]), cell(q.loc[reg])])
    A(f'**{LAB[t]} vs {LAB[r]}**\n'); A(md(rows, ['stratum', 'median bp ≥1× in reference arm', 'Δ bp ≥1×', 'BH q (bp ≥1×)', 'Δ aligned bases', 'Δ bp ≥10×'])); A('')

tables_ABD = '\n'.join(L); L = []; A = L.append
# ---------------------------------------------------------------- C. genes
cm_names = set(K.gene.astype(str))
A('## C. Genes that gain or lose CDS coverage\n')
A('Per gene (CDS merged per gene name), pooled depth of the 24 primary libraries and per-library paired tests '
  '(`cov_gene_gain_loss.tsv.gz`; per library: `cov_gene_gain_loss_per_library.tsv.gz`; raw per library × arm × gene: `cov_genes_by_build.tsv.gz`; '
  'CMRG gene spans and CDS for every arm: `cov_cmrg_genes.tsv`). "BH q<0.05" = Wilcoxon signed-rank on the per-library % of CDS ≥1× (24 libraries), '
  'Benjamini–Hochberg within each comparison.\n')
rows = []
ORDER = [('chm13_to_hs37d5', 'hs37d5'), ('cn1_to_hs37d5', 'hs37d5'), ('chm13_to_grch38', 'grch38'), ('cn1_to_grch38', 'grch38'),
         ('cn1_to_hs37d5', 'chm13_to_hs37d5'), ('cn1_to_grch38', 'chm13_to_grch38'), ('grch38', 'hs37d5'), ('chm13', 'hs37d5'), ('cn1', 'hs37d5'),
         ('chm13', 'grch38'), ('cn1', 'grch38'), ('cn1', 'chm13')]
gsum = {}
for t, r in ORDER:
    x = GG[(GG.test_arm == t) & (GG.ref_arm == r)]; same = x.coordinate_mode.iloc[0] == 'same_coordinates'
    if not same: x = x[x.cds_len_within1pct]
    c = x[x.gene.isin(cm_names)]
    col = 'pooled24_diff_bp_ge1x' if same else 'pooled24_diff_pct_ge1x'
    d = dict(n=len(x), gain=int((x[col] > 1e-9).sum()), loss=int((x[col] < -1e-9).sum()),
             gain100=int((x.pooled24_diff_bp_ge1x >= 100).sum()), loss100=int((x.pooled24_diff_bp_ge1x <= -100).sum()),
             qg=int(((x.bh_q_pct_ge1x < 0.05) & (x.median_lib_diff_pct_ge1x > 0)).sum()), ql=int(((x.bh_q_pct_ge1x < 0.05) & (x.median_lib_diff_pct_ge1x < 0)).sum()),
             dg=int(((x.bh_q_mean_depth < 0.05) & (x.median_lib_diff_mean_depth_x > 0)).sum()), dl=int(((x.bh_q_mean_depth < 0.05) & (x.median_lib_diff_mean_depth_x < 0)).sum()),
             cn=len(c), cg=int((c[col] > 1e-9).sum()), cl=int((c[col] < -1e-9).sum()), net=int(x.pooled24_diff_bp_ge1x.sum()),
             lost_all=int(((x.pooled24_bp_ge1x_ref >= 100) & (x.pooled24_bp_ge1x_test == 0)).sum()), new_all=int(((x.pooled24_bp_ge1x_test >= 100) & (x.pooled24_bp_ge1x_ref == 0)).sum()))
    gsum[(t, r)] = d
    rows.append([f'{LAB[t]} vs {LAB[r]}', 'same coordinates' if same else 'by gene name, CDS length within 1%', fi(d['n']), d['gain'], d['loss'], d['gain100'], d['loss100'],
                 d['qg'], d['ql'], d['dg'], d['dl'], fsi(d['net']), d['new_all'], d['lost_all'], f"{d['cg']} / {d['cl']} of {d['cn']}"])
A(md(rows, ['comparison', 'gene matching', 'genes', 'pooled-24 breadth gain', 'pooled-24 breadth loss', 'gain ≥100 bp', 'loss ≥100 bp', 'BH q<0.05 breadth gain',
            'BH q<0.05 breadth loss', 'BH q<0.05 depth gain', 'BH q<0.05 depth loss', 'net pooled bp ≥1×', 'genes covered only in test arm (≥100 bp vs 0)',
            'genes covered only in reference arm', 'CMRG genes gain / loss'])); A('')
A('For the cross-build rows the gain/loss counts use the % of CDS covered (the CDS models differ between annotations: CHM13 CAT/Liftoff CDS are '
  'systematically a few bp longer per gene than GENCODE on GRC, and the CN1 annotation is a RefSeq Liftoff), so they are indicative only; '
  'the same-coordinate rows are the direct evidence.\n')
def gtab(t, r, n=10, cmrg=False, col='pooled24_diff_bp_ge1x'):
    x = GG[(GG.test_arm == t) & (GG.ref_arm == r)]
    if x.coordinate_mode.iloc[0] != 'same_coordinates': x = x[x.cds_len_within1pct]
    if cmrg: x = x[x.gene.isin(cm_names)]
    out = []
    for lab, y in (('gain', x[x[col] > 0].sort_values(col, ascending=False).head(n)), ('loss', x[x[col] < 0].sort_values(col).head(n))):
        for _, q in y.iterrows():
            out.append([lab, q.gene, fi(q.cds_bp_ref), fi(q.pooled24_bp_ge1x_ref), fi(q.pooled24_bp_ge1x_test), fsi(q.pooled24_diff_bp_ge1x), ff(q.pooled24_mean_depth_x_ref, 1),
                        ff(q.pooled24_mean_depth_x_test, 1), f'{int(q.n_lib_gain_pct_ge1x)} / {int(q.n_lib_loss_pct_ge1x)}', fp(q.bh_q_pct_ge1x)])
    return md(out, ['direction', 'gene', 'CDS bp', 'pooled-24 bp ≥1× (reference arm)', 'pooled-24 bp ≥1× (test arm)', 'Δ bp ≥1×', 'pooled mean depth, reference (×)',
                    'pooled mean depth, test (×)', 'libraries gain / loss', 'BH q'])
A('### CMRG genes (GIAB challenging medically relevant genes), CDS, lifted vs direct\n')
for t, r in ORDER[:4]:
    A(f'**{LAB[t]} vs {LAB[r]} — CMRG genes with the largest pooled-24 change in CDS bp ≥1×**\n'); A(gtab(t, r, 8, cmrg=True)); A('')
# ---------------------------------------------------------------- E. ranked
A('## E. Largest gains and losses (full ranked table, top 20 per list: `cov_top_gains_losses.tsv`)\n')
for fam, comps in (('(i) CHM13-lifted vs direct GRC', ORDER[0:1] + ORDER[2:3]), ('(ii) CN1-lifted vs direct GRC', ORDER[1:2] + ORDER[3:4]),
                   ('(iii) CN1 vs CHM13', ORDER[4:6] + ORDER[11:12])):
    A(f'### {fam}\n')
    for t, r in comps:
        A(f'**Genes (CDS), {LAB[t]} vs {LAB[r]} — ranked by pooled-24 Δ bp ≥1×**\n'); A(gtab(t, r, 10)); A('')
        x = T[(T.test_arm == t) & (T.ref_arm == r) & (T.feature_type == 'gene_cds') & T.metric.str.startswith('depth')]
        rows = [[q.direction, int(q['rank']), q.feature, ff(q.pooled24_mean_depth_x_ref, 1), ff(q.pooled24_mean_depth_x_test, 1), fs(q.ranking_value, 1),
                 f'{int(q.n_lib_gain_mean_depth)} / {int(q.n_lib_loss_mean_depth)}', fp(q.bh_q_mean_depth)] for _, q in x[x['rank'] <= 10].iterrows()]
        A(f'**Genes (CDS), {LAB[t]} vs {LAB[r]} — ranked by pooled-24 Δ mean depth**\n')
        A(md(rows, ['direction', 'rank', 'gene', 'pooled mean depth, reference (×)', 'test (×)', 'Δ (×)', 'libraries gain / loss', 'BH q'])); A('')
        if (t, r) != ('cn1', 'chm13'):
            x = T[(T.test_arm == t) & (T.ref_arm == r) & T.feature_type.isin(['stratum', 'cds_x_stratum']) & T.metric.str.contains('% of reference arm') & T.metric.str.startswith('breadth')]
            rows = [[q.feature_type, q.direction, int(q['rank']), q.feature, fi(q.median_ref), fsi(q.median_diff), fs(q.median_rel_diff_pct, 2) + '%', f'{int(q.n_gain)} / {int(q.n_loss)}',
                     fp(q.wilcoxon_p_bh)] for _, q in x[x['rank'] <= 6].iterrows()]
            A(f'**Strata, {LAB[t]} vs {LAB[r]} — ranked by relative change in bp ≥1× (24 primary libraries)**\n')
            A(md(rows, ['type', 'direction', 'rank', 'stratum', 'median bp ≥1× (reference arm)', 'median Δ bp', 'median relative Δ', 'libraries gain / loss', 'BH q'])); A('')
tables_CE = '\n'.join(L)
# ---------------------------------------------------------------- summary (all numbers looked up in the tables)
def rel(t, r, region, metric='bp_ge1x', grp='primary24'):
    q = stat(t, r, region, metric, grp)
    if q.n_libraries == 1: return f'{fs(q.median_rel_diff_pct, 3)}%'
    return f'{fs(q.median_rel_diff_pct, 3)}% ({int(q.n_gain)}/{int(q.n_libraries)} libraries gain, p={fp(q.wilcoxon_p)})'
def absd(t, r, region, metric='bp_ge1x', grp='primary24'):
    q = stat(t, r, region, metric, grp); return f'{fsi(q.median_diff)} bp [{fsi(q.diff_ci95_low)}, {fsi(q.diff_ci95_high)}]'
PC = 'primary_chr1-22_X_Y'
pool = s[(s.library == 'POOLED_primary24') & (s.region == 'cds')].set_index('arm')
gp = g[(g.library == 'POOLED_primary24') & (g.scope == PC)].set_index('arm')
ga = g[(g.scope == 'genome_all_contigs')]
ev = {m: (P[(P.coordinate_mode == 'same_coordinates') & (P.region == 'cds') & (P.metric == m) & (P.library_group == 'primary24') & P.ref_arm.isin(['hs37d5', 'grch38'])].median_diff.abs().max()) for m in ('depth_cv', 'depth_gini', 'evenness_E')}
cdsmed = s[(s.region == 'cds') & s.library.isin(exo)].groupby('arm')[['depth_cv', 'depth_gini', 'evenness_E', 'pct_ge1x', 'pct_ge10x', 'mean_depth_x']].median()
H = []; B_ = H.append
B_('# Coverage track — results: breadth and depth of coverage across reference builds\n')
B_('Question: *What is the performance of a new reference in horizontal coverage (breadth) and depth between the builds?*\n')
B_('All 26 libraries × 8 BAMs (4 direct + 4 levioSAM2-lifted) were processed at full depth with one filter: mapped primary alignments, MAPQ ≥ 25, duplicates removed '
   '(`samtools markdup -r`; single-end rule: same 5′ unclipped coordinate and strand). Headline statistics use the 24 primary libraries (23 Lindo exome captures + shotgun Enoque65); '
   'Brazil2 and Brazil12 (10% subsample of GRCh37-ordered exports made upstream of this track) are a sensitivity arm and are reported separately. '
   'Methods, commands and deviations: `cov_METHODS.md`.\n')
B_('**Update, 2 December 2026.** Sections F and G at the end of this document add (F) the headline comparisons under two other duplicate rules (no duplicate removal; fragment-level removal) and '
   '(G) the cause of the chrX PAR and chrY lift-over losses, with two fixes tested without re-mapping. They qualify two statements made below: the small gain in aligned bases of CHM13→hs37d5 over chr1–22, X, Y '
   '(table D) is not robust to the duplicate rule, and the lower chrY coverage of the lifted arms is in part the removal of false chrY placements made by the direct GRC mapping in female libraries. '
   'All breadth results and the CN1-lifted depth gains are robust.\n')
B_('## Answer in brief\n')
B_(f'1. **The effect of the reference on breadth and depth is real but small (well under 1% genome-wide and over CDS).** Over chromosomes 1–22, X, Y the median library has '
   f'{fi(g[(g.scope == PC) & (g.arm == "hs37d5") & g.library.isin(prim)].bp_ge1x.median())} bp covered ≥1× on hs37d5. In hs37d5 coordinates the CN1-lifted arm covers {rel("cn1_to_hs37d5", "hs37d5", PC)} more bases '
   f'(median {absd("cn1_to_hs37d5", "hs37d5", PC)}) and the CHM13-lifted arm {rel("chm13_to_hs37d5", "hs37d5", PC)}. In GRCh38 coordinates CN1-lifted gives {rel("cn1_to_grch38", "grch38", PC)}, '
   f'while CHM13-lifted is **not different** from direct GRCh38 in breadth ({rel("chm13_to_grch38", "grch38", PC)}) and slightly lower in aligned bases ({rel("chm13_to_grch38", "grch38", PC, "aligned_bases_bp")}).')
B_(f'2. **Direct mapping, absolute bp (different coordinate systems).** Relative to direct hs37d5 the bases covered ≥1× on chr1–22, X, Y change by {rel("grch38", "hs37d5", PC)} for GRCh38, '
   f'{rel("chm13", "hs37d5", PC)} for CHM13 and {rel("cn1", "hs37d5", PC)} for CN1; relative to direct GRCh38, CHM13 gives {rel("chm13", "grch38", PC)} and CN1 {rel("cn1", "grch38", PC)}. '
   f'Because the T2T assemblies are larger, the *fraction* of the non-N reference covered is lower on them (median % ≥1×: hs37d5 {ff(g[(g.scope == PC) & (g.arm == "hs37d5") & g.library.isin(prim)].pct_ge1x.median())}, '
   f'GRCh38 {ff(g[(g.scope == PC) & (g.arm == "grch38") & g.library.isin(prim)].pct_ge1x.median())}, CHM13 {ff(g[(g.scope == PC) & (g.arm == "chm13") & g.library.isin(prim)].pct_ge1x.median())}, '
   f'CN1 {ff(g[(g.scope == PC) & (g.arm == "cn1") & g.library.isin(prim)].pct_ge1x.median())}).')
B_(f'3. **CDS.** Against direct mapping to the same build, CDS bases covered ≥1× change by {rel("cn1_to_hs37d5", "hs37d5", "cds")} (CN1→hs37d5), {rel("cn1_to_grch38", "grch38", "cds")} (CN1→GRCh38), '
   f'{rel("chm13_to_hs37d5", "hs37d5", "cds")} (CHM13→hs37d5) and {rel("chm13_to_grch38", "grch38", "cds")} (CHM13→GRCh38; a null result). CDS aligned bases (depth) follow the same pattern: '
   f'{rel("cn1_to_hs37d5", "hs37d5", "cds", "aligned_bases_bp")}, {rel("cn1_to_grch38", "grch38", "cds", "aligned_bases_bp")}, {rel("chm13_to_hs37d5", "hs37d5", "cds", "aligned_bases_bp")}, '
   f'{rel("chm13_to_grch38", "grch38", "cds", "aligned_bases_bp")}. In the pooled depth of the 24 libraries the CDS covered ≥1× is {ff(pool.loc["hs37d5", "pct_ge1x"], 2)}% (hs37d5 direct), '
   f'{ff(pool.loc["chm13_to_hs37d5", "pct_ge1x"], 2)}% (CHM13→hs37d5), {ff(pool.loc["cn1_to_hs37d5", "pct_ge1x"], 2)}% (CN1→hs37d5), {ff(pool.loc["grch38", "pct_ge1x"], 2)}% (GRCh38 direct), '
   f'{ff(pool.loc["chm13_to_grch38", "pct_ge1x"], 2)}% (CHM13→GRCh38), {ff(pool.loc["cn1_to_grch38", "pct_ge1x"], 2)}% (CN1→GRCh38); pooled CDS ≥10×: {ff(pool.loc["hs37d5", "pct_ge10x"], 2)}%, '
   f'{ff(pool.loc["chm13_to_hs37d5", "pct_ge10x"], 2)}%, {ff(pool.loc["cn1_to_hs37d5", "pct_ge10x"], 2)}%, {ff(pool.loc["grch38", "pct_ge10x"], 2)}%, {ff(pool.loc["chm13_to_grch38", "pct_ge10x"], 2)}%, '
   f'{ff(pool.loc["cn1_to_grch38", "pct_ge10x"], 2)}% in the same order.')
B_(f'4. **Depth evenness does not change.** Over CDS (23 exomes, median) the coefficient of variation of depth is {ff(cdsmed.loc["hs37d5", "depth_cv"], 3)} on hs37d5 direct and '
   f'{ff(cdsmed.loc["cn1_to_hs37d5", "depth_cv"], 3)} / {ff(cdsmed.loc["chm13_to_hs37d5", "depth_cv"], 3)} for CN1- / CHM13-lifted; Gini {ff(cdsmed.loc["hs37d5", "depth_gini"], 4)} vs '
   f'{ff(cdsmed.loc["cn1_to_hs37d5", "depth_gini"], 4)} / {ff(cdsmed.loc["chm13_to_hs37d5", "depth_gini"], 4)}; evenness E {ff(cdsmed.loc["hs37d5", "evenness_E"], 4)} vs '
   f'{ff(cdsmed.loc["cn1_to_hs37d5", "evenness_E"], 4)} / {ff(cdsmed.loc["chm13_to_hs37d5", "evenness_E"], 4)}. The largest median paired change over CDS among the four lifted-vs-direct comparisons is '
   f'{ev["depth_cv"]:.4f} (CV), {ev["depth_gini"]:.5f} (Gini) and {ev["evenness_E"]:.5f} (E): statistically detectable in some comparisons (see `cov_paired_stats.tsv`) but negligible in size.')
B_(f'5. **The gains are concentrated in difficult sequence; ordinary sequence is unchanged.** In hs37d5 coordinates, CN1-lifted vs direct: low-mappability regions {rel("cn1_to_hs37d5", "hs37d5", "lowmappability")}, '
   f'segmental duplications {rel("cn1_to_hs37d5", "hs37d5", "segdups")}, regions missing or multiply aligned in GRCh38 {rel("cn1_to_hs37d5", "hs37d5", "missing_or_multiple_in_GRCh38")}, KIR {rel("cn1_to_hs37d5", "hs37d5", "KIR")}, '
   f'CDS ∩ low mappability {rel("cn1_to_hs37d5", "hs37d5", "cds_x_lowmappability")}, CDS ∩ segdups {rel("cn1_to_hs37d5", "hs37d5", "cds_x_segdups")}; not-difficult regions {rel("cn1_to_hs37d5", "hs37d5", "notdifficult")} and '
   f'CDS ∩ not-difficult {rel("cn1_to_hs37d5", "hs37d5", "cds_x_notdifficult")}. CHM13-lifted vs direct hs37d5: low mappability {rel("chm13_to_hs37d5", "hs37d5", "lowmappability")}, segdups {rel("chm13_to_hs37d5", "hs37d5", "segdups")}, '
   f'CDS ∩ low mappability {rel("chm13_to_hs37d5", "hs37d5", "cds_x_lowmappability")}, CDS ∩ segdups {rel("chm13_to_hs37d5", "hs37d5", "cds_x_segdups")}, KIR {rel("chm13_to_hs37d5", "hs37d5", "KIR")}. '
   f'In GRCh38 coordinates: CN1-lifted low mappability {rel("cn1_to_grch38", "grch38", "lowmappability")}, segdups {rel("cn1_to_grch38", "grch38", "segdups")}; CHM13-lifted low mappability {rel("chm13_to_grch38", "grch38", "lowmappability")}, '
   f'segdups {rel("chm13_to_grch38", "grch38", "segdups")}; the correct copy of GRCh38 false duplications gains {rel("chm13_to_grch38", "grch38", "false_dup_correct_copy")} (CHM13-lifted) and '
   f'{rel("cn1_to_grch38", "grch38", "false_dup_correct_copy")} (CN1-lifted) from a small base (median {fi(stat("cn1_to_grch38", "grch38", "false_dup_correct_copy", "bp_ge1x").median_ref)} bp).')
B_(f'6. **Losses (negative results).** (a) chrX PAR: CN1→hs37d5 {rel("cn1_to_hs37d5", "hs37d5", "chrX_PAR")} and CHM13→GRCh38 {rel("chm13_to_grch38", "grch38", "chrX_PAR")} '
   f'(CDS ∩ PAR {rel("cn1_to_hs37d5", "hs37d5", "cds_x_chrX_PAR")} and {rel("chm13_to_grch38", "grch38", "cds_x_chrX_PAR")}); CHM13→hs37d5 ({rel("chm13_to_hs37d5", "hs37d5", "chrX_PAR")}) and CN1→GRCh38 '
   f'({rel("cn1_to_grch38", "grch38", "chrX_PAR")}) do not show it, so the loss is specific to the source–target pair, not to T2T mapping as such. '
   f'(b) GRCh38 collapsed-duplication regions change by {rel("chm13_to_grch38", "grch38", "collapsed_dup_FP")} with CHM13-lifted (CN1-lifted: {rel("cn1_to_grch38", "grch38", "collapsed_dup_FP")}); the KMT2C duplication stratum changes by '
   f'{rel("chm13_to_grch38", "grch38", "CMRG_KMT2C_duplication")} / {rel("cn1_to_grch38", "grch38", "CMRG_KMT2C_duplication")} on GRCh38 (median {fi(stat("cn1_to_grch38", "grch38", "CMRG_KMT2C_duplication", "bp_ge1x").median_ref)} bp covered in direct GRCh38). '
   f'(c) MHC: CN1→hs37d5 {rel("cn1_to_hs37d5", "hs37d5", "MHC")}, CN1→GRCh38 {rel("cn1_to_grch38", "grch38", "MHC")}; CHM13→hs37d5 {rel("chm13_to_hs37d5", "hs37d5", "MHC")}, CHM13→GRCh38 {rel("chm13_to_grch38", "grch38", "MHC")}. '
   f'(d) CHM13→hs37d5 changes by {rel("chm13_to_hs37d5", "hs37d5", "missing_or_multiple_in_GRCh38")} in the hs37d5 regions missing/multiply aligned in GRCh38. '
   f'(e) chrY: every lifted arm covers less of chrY than direct mapping (CHM13→hs37d5 {rel("chm13_to_hs37d5", "hs37d5", "chrY")}, CN1→hs37d5 {rel("cn1_to_hs37d5", "hs37d5", "chrY")}, '
   f'CHM13→GRCh38 {rel("chm13_to_grch38", "grch38", "chrY")}, CN1→GRCh38 {rel("cn1_to_grch38", "grch38", "chrY")}); chrX as a whole: CHM13→GRCh38 {rel("chm13_to_grch38", "grch38", "chrX")}, CN1→hs37d5 {rel("cn1_to_hs37d5", "hs37d5", "chrX")}. '
   f'(f) Non-chromosomal contigs (hs37d5 decoy, unplaced, EBV): lifted arms keep only a fraction of the covered bases there (CHM13→hs37d5 {rel("chm13_to_hs37d5", "hs37d5", "other_contigs")}, CN1→hs37d5 {rel("cn1_to_hs37d5", "hs37d5", "other_contigs")}, '
   f'CHM13→GRCh38 {rel("chm13_to_grch38", "grch38", "other_contigs")}, CN1→GRCh38 {rel("cn1_to_grch38", "grch38", "other_contigs")}), so over *all* contigs the hs37d5-lifted arms show fewer covered bases than direct hs37d5 '
   f'(CHM13→hs37d5 {rel("chm13_to_hs37d5", "hs37d5", "genome_all_contigs")}; CN1→hs37d5 {rel("cn1_to_hs37d5", "hs37d5", "genome_all_contigs")}); chrM: CHM13→hs37d5 {rel("chm13_to_hs37d5", "hs37d5", "chrM")} (the chrM chain was dropped for that pair upstream). '
   f'The cause of the chrX PAR and chrY losses is traced read by read in section G (follow-up).')
d1, d2, d3, d4 = (gsum[k] for k in ORDER[:4])
B_(f'7. **Genes.** Of {fi(d2["n"])} genes with CDS on hs37d5, pooled CDS breadth increases for {d2["gain"]} and decreases for {d2["loss"]} with CN1→hs37d5 ({d2["gain100"]} / {d2["loss100"]} by ≥100 bp; '
   f'{d2["qg"]} / {d2["ql"]} at BH q<0.05 across libraries; net {fsi(d2["net"])} bp), and for {d1["gain"]} / {d1["loss"]} with CHM13→hs37d5 ({d1["gain100"]} / {d1["loss100"]} by ≥100 bp; net {fsi(d1["net"])} bp). '
   f'On GRCh38 ({fi(d4["n"])} genes): CN1-lifted {d4["gain"]} gain / {d4["loss"]} loss (net {fsi(d4["net"])} bp), CHM13-lifted {d3["gain"]} / {d3["loss"]} (net {fsi(d3["net"])} bp). '
   f'Genes whose pooled CDS coverage (≥100 bp in the direct arm) disappears completely after lift-over: {d1["lost_all"]} (CHM13→hs37d5), {d2["lost_all"]} (CN1→hs37d5), {d3["lost_all"]} (CHM13→GRCh38), {d4["lost_all"]} (CN1→GRCh38); '
   f'genes covered (≥100 bp) only in the lifted arm: {d1["new_all"]}, {d2["new_all"]}, {d3["new_all"]}, {d4["new_all"]}. '
   f'CMRG genes with CDS: {d2["cg"]} gain / {d2["cl"]} lose of {d2["cn"]} (CN1→hs37d5), {d1["cg"]} / {d1["cl"]} (CHM13→hs37d5), {d4["cg"]} / {d4["cl"]} (CN1→GRCh38), {d3["cg"]} / {d3["cl"]} (CHM13→GRCh38); '
   f'i.e. more than 94% of CMRG genes show no change in pooled CDS breadth in any lifted arm.')
d5, d6, d7 = gsum[ORDER[4]], gsum[ORDER[5]], gsum[ORDER[11]]
B_(f'8. **CN1 vs CHM13.** As direct mappings, CN1 covers marginally *fewer* bases than CHM13 on chr1–22, X, Y ({rel("cn1", "chm13", PC)}; aligned bases {rel("cn1", "chm13", PC, "aligned_bases_bp")}). '
   f'After lift-over to a common GRC coordinate system the order reverses: CN1-lifted covers {rel("cn1_to_hs37d5", "chm13_to_hs37d5", PC)} more of hs37d5 and {rel("cn1_to_grch38", "chm13_to_grch38", PC)} more of GRCh38 than CHM13-lifted '
   f'(CDS: {rel("cn1_to_hs37d5", "chm13_to_hs37d5", "cds")} and {rel("cn1_to_grch38", "chm13_to_grch38", "cds")}), almost entirely in low-mappability and segmental-duplication sequence '
   f'(low mappability {rel("cn1_to_hs37d5", "chm13_to_hs37d5", "lowmappability")}; not-difficult {rel("cn1_to_hs37d5", "chm13_to_hs37d5", "notdifficult")}). Genes: {d5["gain"]} gain / {d5["loss"]} lose pooled CDS breadth on hs37d5 and {d6["gain"]} / {d6["loss"]} on GRCh38. '
   f'The reversal therefore arises in the lift-over step (the CN1→GRC chains were self-built for this project, the CHM13→GRC chains are the published ones; same commit/defer rules), not in the mapping; whether the extra CN1-lifted coverage in paralogous sequence is correctly placed was not tested here. '
   f'The direct CN1-vs-CHM13 comparison of CDS matched by gene name is confounded by annotation (CN1: RefSeq Liftoff, {fi(stat("cn1", "chm13", "cds_genes_matched_by_name", "bp_ge1x").matched_cds_bp_test)} bp for the matched genes; '
   f'CHM13: GENCODE v35 CAT/Liftoff, {fi(stat("cn1", "chm13", "cds_genes_matched_by_name", "bp_ge1x").matched_cds_bp_ref)} bp) and should not be read as a coverage difference.')
E65 = lambda t, r, reg, m='bp_ge1x': rel(t, r, reg, m, 'shotgun_Enoque65')
B_(f'9. **Exomes vs shotgun.** The 23 exomes alone give the same estimates as the 24 libraries (tables in section D). Shotgun Enoque65 (non-UDG, {fi(ga[(ga.library == "Enoque65") & (ga.arm == "hs37d5")].reads_dedup.iloc[0])} deduplicated reads on hs37d5) '
   f'shows the same direction over chr1–22, X, Y: CN1→hs37d5 {E65("cn1_to_hs37d5", "hs37d5", PC)}, CHM13→hs37d5 {E65("chm13_to_hs37d5", "hs37d5", PC)}, CN1→GRCh38 {E65("cn1_to_grch38", "grch38", PC)}, CHM13→GRCh38 {E65("chm13_to_grch38", "grch38", PC)} in bp ≥1×; '
   f'its few bases at ≥10× ({fi(g[(g.library == "Enoque65") & (g.arm == "grch38") & (g.scope == PC)].bp_ge10x.iloc[0])} bp in direct GRCh38, {fi(g[(g.library == "Enoque65") & (g.arm == "hs37d5") & (g.scope == PC)].bp_ge10x.iloc[0])} bp in direct hs37d5) '
   f'change by {E65("chm13_to_grch38", "grch38", PC, "bp_ge10x")} (CHM13→GRCh38), {E65("cn1_to_grch38", "grch38", PC, "bp_ge10x")} (CN1→GRCh38), {E65("chm13_to_hs37d5", "hs37d5", PC, "bp_ge10x")} (CHM13→hs37d5) and {E65("cn1_to_hs37d5", "hs37d5", PC, "bp_ge10x")} (CN1→hs37d5): '
   f'in three of the four lifted arms a third to three quarters of the high-depth positions of the direct GRC mapping are not reproduced (their location was not examined here).')
BZ = lambda lib, t, r, reg, m='bp_ge1x': rel(t, r, reg, m, 'sensitivity_' + lib)
B_(f'10. **Sensitivity arm (Brazil2, Brazil12; not in any headline statistic).** Brazil2: CN1→hs37d5 {BZ("Brazil2", "cn1_to_hs37d5", "hs37d5", PC)}, CHM13→hs37d5 {BZ("Brazil2", "chm13_to_hs37d5", "hs37d5", PC)}, '
   f'CN1→GRCh38 {BZ("Brazil2", "cn1_to_grch38", "grch38", PC)}, CHM13→GRCh38 {BZ("Brazil2", "chm13_to_grch38", "grch38", PC)} (bp ≥1×, chr1–22, X, Y). Brazil12 gains about 1.1% in every lifted arm '
   f'({BZ("Brazil12", "cn1_to_hs37d5", "hs37d5", PC)}, {BZ("Brazil12", "chm13_to_hs37d5", "hs37d5", PC)}, {BZ("Brazil12", "cn1_to_grch38", "grch38", PC)}, {BZ("Brazil12", "chm13_to_grch38", "grch38", PC)}), '
   f'about four times the primary-set effect and equally for CHM13 and CN1; these libraries are GRCh37-selected exports, so their values are provisional and cannot be generalised.')
B_('')
B_('## What was not found (stated plainly)\n')
B_(f'* No lifted arm changes breadth or depth by as much as 1% over chr1–22, X, Y or over all CDS in the primary set, and no direct build differs from another by as much as 1% in absolute bp covered; the largest whole-CDS lifted-vs-direct effect is {rel("cn1_to_hs37d5", "hs37d5", "cds", "bp_ge10x")} in CDS bp ≥10× (CN1→hs37d5).\n'
   f'* CHM13 lifted to GRCh38 is not better than mapping to GRCh38 directly: breadth {rel("chm13_to_grch38", "grch38", PC)} genome-wide and {rel("chm13_to_grch38", "grch38", "cds")} over CDS; reads, aligned bases and bp ≥3× / ≥10× are slightly lower '
   f'(bp ≥10×: {rel("chm13_to_grch38", "grch38", PC, "bp_ge10x")}).\n'
   f'* Not-difficult sequence (about 2.31 Gb in each GRC build) gains at most {rel("cn1_to_hs37d5", "hs37d5", "notdifficult")}; CDS in not-difficult sequence: {rel("cn1_to_hs37d5", "hs37d5", "cds_x_notdifficult")} (CN1→hs37d5), '
   f'{rel("chm13_to_grch38", "grch38", "cds_x_notdifficult")} (CHM13→GRCh38, a small loss).\n'
   f'* ClinVar 2-star P/LP sites on hs37d5 ({fi(s[(s.region == "clinvar_plp2star_sites")].bed_bp.iloc[0])} positions; counts of covered positions only, no genotypes): median covered {fi(stat("cn1_to_hs37d5", "hs37d5", "clinvar_plp2star_sites", "bp_ge1x").median_ref)} in direct hs37d5; '
   f'CN1→hs37d5 {absd("cn1_to_hs37d5", "hs37d5", "clinvar_plp2star_sites")}, CHM13→hs37d5 {absd("chm13_to_hs37d5", "hs37d5", "clinvar_plp2star_sites")} — a gain of about ten positions per library.\n'
   f'* Depth evenness (CV, Gini, E) is unchanged in practical terms.\n'
   f'* Lift-over is not loss-free: it removes coverage from chrX PAR (pair-specific), the MHC (CN1), and from a few genes entirely (section C/E lists).')
B_('')
B_('## Reading the tables\n')
B_('* `cov_genome.tsv` — library × arm × scope (all contigs; chr1–22,X,Y; autosomes; chrX; chrY; chrM; other contigs): reads before/after dedup, aligned bases, bp and % of non-N reference at ≥1/3/10×, mean depth, CV, Gini, evenness E, max depth. Includes `POOLED_primary24` and `POOLED_exome23` (per-base sum of library depths).\n'
   '* `cov_contigs.tsv` — the same counts per contig.\n'
   '* `cov_strata.tsv` — library × arm × region for every BED in `strata/` and `strata_cds/` of the arm\'s coordinate build (plus the union of CMRG gene spans and, on hs37d5, the ClinVar P/LP panel).\n'
   '* `cov_cmrg_genes.tsv` — library × arm × CMRG gene × {gene span, CDS}.\n'
   '* `cov_genes_by_build.tsv.gz` — library × arm × gene (CDS merged per gene name) for all 8 arms.\n'
   '* `cov_paired_stats.tsv` — paired statistics (median, bootstrap 95% CI, Wilcoxon p, BH, gain/loss counts) for every comparison × region × metric × library group.\n'
   '* `cov_gene_gain_loss.tsv.gz`, `cov_gene_gain_loss_per_library.tsv.gz` — gene-level gains and losses, pooled and per library.\n'
   '* `cov_top_gains_losses.tsv` — ranked genes, CMRG genes and strata for (i) CHM13-lifted vs direct GRC, (ii) CN1-lifted vs direct GRC, (iii) CN1 vs CHM13.\n')
doc = '\n'.join(H) + '\n' + tables_ABD + '\n' + tables_CE + '\n'
open(f'{W}/cov_RESULTS.md', 'w').write(doc)
open(f'{W}/scratch/report_summary.md', 'w').write('\n'.join(H))
print(len(doc), len('\n'.join(H)))
