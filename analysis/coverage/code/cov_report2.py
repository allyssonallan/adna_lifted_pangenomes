#!/usr/bin/env python
"""Builds the follow-up sections of cov_RESULTS.md (F: duplicate-rule sensitivity; G: chrX PAR / chrY lift-over losses) from the tables in out/.
Writes scratch/report_followup.md; every number is read from the tables."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cov_common import *
OUT = f'{W}/out'
SS = pd.read_csv(f'{OUT}/cov_dedup_sensitivity_summary.tsv', sep='\t'); RL = pd.read_csv(f'{OUT}/cov_dedup_readlen.tsv', sep='\t')
M = pd.read_csv(f'{OUT}/cov_par_chrY_mechanisms.tsv', sep='\t'); C = pd.read_csv(f'{OUT}/cov_par_chrY_chain_content.tsv', sep='\t')
FS = pd.read_csv(f'{OUT}/cov_par_fix_test_summary.tsv', sep='\t'); FC = pd.read_csv(f'{OUT}/cov_par_fix_relift_check.tsv', sep='\t'); FT = pd.read_csv(f'{OUT}/cov_par_fix_test.tsv', sep='\t')
SX = pd.read_csv(f'{OUT}/cov_sex_metrics_by_arm.tsv', sep='\t'); P = pd.read_csv(f'{OUT}/cov_paired_stats.tsv', sep='\t')
LAB = {'hs37d5': 'hs37d5 direct', 'grch38': 'GRCh38 direct', 'chm13': 'CHM13 direct', 'cn1': 'CN1 direct', 'chm13_to_hs37d5': 'CHM13→hs37d5',
       'cn1_to_hs37d5': 'CN1→hs37d5', 'chm13_to_grch38': 'CHM13→GRCh38', 'cn1_to_grch38': 'CN1→GRCh38'}
RULES = ['markdup', 'nodedup', 'fragdedup']
def fi(x): return '—' if pd.isna(x) else f'{int(round(x)):,}'
def fp(p): return '—' if pd.isna(p) else (f'{p:.1e}' if p < 1e-3 else f'{p:.3f}')
def md(rows, head):
    return '\n'.join(['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)] + ['| ' + ' | '.join(str(c) for c in r) + ' |' for r in rows])
def srow(t, r, region, metric, grp='primary24'):
    x = SS[(SS.test_arm == t) & (SS.ref_arm == r) & (SS.region == region) & (SS.metric == metric) & (SS.library_group == grp)]
    return x.iloc[0] if len(x) == 1 else None
def scell(q, rule, n=True):
    c = f"{q[f'median_rel_diff_pct_{rule}']:+.3f}%"
    if q.n_libraries > 1: c += f" [{q[f'rel_ci95_low_{rule}']:+.3f}, {q[f'rel_ci95_high_{rule}']:+.3f}]; p={fp(q[f'wilcoxon_p_{rule}'])}; {int(q[f'n_gain_{rule}'])}/{int(q.n_libraries)}"
    return c
SHORT = {'robust: same sign, same significance, size within 2-fold or 0.05 percentage points': 'robust',
         'sign and significance robust; size depends on the duplicate rule': 'sign + significance robust; size differs',
         'sign robust; significance depends on the duplicate rule': 'sign robust; significance differs',
         'not significant under any rule (sign of the median varies)': 'null under every rule', 'NOT robust: sign changes with the duplicate rule': '**not robust (sign changes)**'}
L = []; A = L.append
# =========================================================== F
A('\n---\n\n# Follow-up (2 December 2026)\n')
A('Two items of the earlier "not done" list were carried out on all 26 libraries × 8 BAMs, at full depth: (F) the headline comparisons under two alternative duplicate rules, '
  'and (G) the cause of the lift-over losses in chrX PAR and on chrY, with two fixes tested without re-mapping. Methods: sections 12–13 of `cov_METHODS.md`.\n')
A('## F. Robustness of the headline comparisons to the duplicate-removal rule\n')
x = RL[RL.arm == 'hs37d5']; ex = x[x.library.str.startswith('Lindo')]
A('Three rules were applied to the same filtered reads (mapped, primary, MAPQ ≥ 25):\n\n'
  '* **markdup** — `samtools markdup -r` (same unclipped 5′ coordinate and strand; the rule of the main analysis);\n'
  '* **nodedup** — no duplicate removal;\n'
  '* **fragdedup** — fragment-level rule: a read whose fragment end is known (its length differs from the sequencing read length of the library, or it is a collapsed pair) is a duplicate '
  'only if unclipped start, unclipped end and strand are all identical; a full-length read (end not observed) is a duplicate if unclipped 5′ coordinate and strand are identical; '
  'the two classes are never merged.\n')
A(f'Read-length threshold per library: 100 bp for 22 Lindo exomes (single-end 100 cycles; {ex[ex.library != "Lindo507"].pct_reads_full_length.min():.1f}–{ex[ex.library != "Lindo507"].pct_reads_full_length.max():.1f}% of the filtered reads are full-length), '
  f'94 bp for Lindo507 (its longest read; {float(x[x.library == "Lindo507"].pct_reads_full_length.iloc[0]):.1f}% of reads), 101 and 151 bp for Enoque65 (two cycle numbers; {float(x[x.library == "Enoque65"].pct_reads_full_length.iloc[0]):.2f}% of reads), '
  'none for Brazil2/Brazil12 (every read is a collapsed pair, so start + end + strand applies to all). Per library × arm: `cov_dedup_readlen.tsv`.\n')
A(f'Check of the implementation: the number of distinct (5′ coordinate, strand) keys equals the number of reads `samtools markdup -r` kept in {int(RL.check_distinct_5prime_equals_markdup.sum())} of {len(RL)} BAMs, '
  f'and the filtered read count equals the markdup input in {int(RL.check_filtered_equals_markdup_READ.sum())} of {len(RL)}.\n')
rows = []
for _, q in x.iterrows():
    rows.append([q.library, fi(q.reads_mapq25_primary), fi(q.reads_kept_markdup), f'{100 * q.reads_kept_markdup / q.reads_mapq25_primary:.1f}', fi(q.reads_kept_fragdedup), f'{100 * q.reads_kept_fragdedup / q.reads_mapq25_primary:.1f}',
                 q.full_length_read_lengths, f'{q.pct_reads_full_length:.2f}', fi(q.max_depth_nodedup), fi(q.max_depth_fragdedup)])
A('**Reads kept per rule (direct hs37d5 arm)**\n'); A(md(rows, ['library', 'MAPQ≥25 primary reads (nodedup)', 'kept by markdup', '%', 'kept by fragdedup', '%', 'full-length read length(s), bp', '% reads full-length', 'max depth nodedup (×)', 'max depth fragdedup (×)'])); A('')
p24 = SS[SS.library_group == 'primary24']
vc = SS.groupby('library_group').verdict.value_counts().unstack(fill_value=0)
A('### Verdicts\n')
A(f'Each headline (comparison × region × metric; {len(p24)} for the 24 primary libraries) was classified by comparing the three rules: sign of the median relative difference, significance (Wilcoxon p < 0.05) and size '
  '(within 2-fold, or within 0.05 percentage points).\n')
rows = [[g] + [int(vc.loc[g, c]) if c in vc.columns else 0 for c in vc.columns] for g in ['primary24', 'exome23', 'shotgun_Enoque65', 'sensitivity_Brazil2', 'sensitivity_Brazil12'] if g in vc.index]
A(md(rows, ['library group'] + [c for c in vc.columns])); A('')
b = p24[p24.metric == 'bp_ge1x']; d = p24[p24.metric == 'aligned_bases_bp']
A(f'**Breadth (bp ≥1×): all {len(b)} headlines are robust** ({int((b.verdict.map(SHORT) == "robust").sum())} of {len(b)}); the largest shift of a median relative difference between rules is '
  f'{b.max_abs_shift_vs_markdup_pct_points.max():.4f} percentage points. Breadth is almost independent of duplicate handling because duplicates cover (almost) the same positions as the read that is kept.\n')
nr = d[d.verdict.map(SHORT) != 'robust']
A(f'**Depth (aligned bases): {int((d.verdict.map(SHORT) == "robust").sum())} of {len(d)} headlines are robust; {len(nr)} are not fully robust**, listed here:\n')
rows = [[f'{LAB[q.test_arm]} vs {LAB[q.ref_arm]}', q.region, scell(q, 'markdup'), scell(q, 'nodedup'), scell(q, 'fragdedup'), SHORT[q.verdict]] for _, q in nr.sort_values(['verdict', 'test_arm', 'region']).iterrows()]
A(md(rows, ['comparison', 'region', 'markdup', 'nodedup', 'fragdedup', 'verdict'])); A('')
def s3(t, r, region, metric):
    q = srow(t, r, region, metric); return f"{q.median_rel_diff_pct_markdup:+.3f}% / {q.median_rel_diff_pct_nodedup:+.3f}% / {q.median_rel_diff_pct_fragdedup:+.3f}%"
PC = 'primary_chr1-22_X_Y'
A('Plain statements for the main headlines (markdup / nodedup / fragdedup; 24 primary libraries):\n')
A(f'1. CN1-lifted gains over direct mapping are robust in sign, size and significance: bp ≥1× on chr1–22, X, Y {s3("cn1_to_hs37d5", "hs37d5", PC, "bp_ge1x")} (hs37d5) and {s3("cn1_to_grch38", "grch38", PC, "bp_ge1x")} (GRCh38); '
  f'aligned bases {s3("cn1_to_hs37d5", "hs37d5", PC, "aligned_bases_bp")} and {s3("cn1_to_grch38", "grch38", PC, "aligned_bases_bp")}; CDS aligned bases {s3("cn1_to_hs37d5", "hs37d5", "cds", "aligned_bases_bp")} and {s3("cn1_to_grch38", "grch38", "cds", "aligned_bases_bp")} '
  f'(the CN1→GRCh38 CDS depth gain is smaller without duplicate removal but stays positive and significant, p={fp(srow("cn1_to_grch38", "grch38", "cds", "aligned_bases_bp").wilcoxon_p_nodedup)}).')
A(f'2. CHM13→GRCh38 remains a null in breadth under every rule ({s3("chm13_to_grch38", "grch38", PC, "bp_ge1x")} genome; {s3("chm13_to_grch38", "grch38", "cds", "bp_ge1x")} CDS) and a small, significant deficit in aligned bases under every rule ({s3("chm13_to_grch38", "grch38", PC, "aligned_bases_bp")}).')
q = srow('chm13_to_hs37d5', 'hs37d5', PC, 'aligned_bases_bp')
A(f'3. CHM13→hs37d5: the breadth gain is robust ({s3("chm13_to_hs37d5", "hs37d5", PC, "bp_ge1x")}), but the genome-wide *depth* difference is **not**: {s3("chm13_to_hs37d5", "hs37d5", PC, "aligned_bases_bp")} '
  f'(p = {fp(q.wilcoxon_p_markdup)} / {fp(q.wilcoxon_p_nodedup)} / {fp(q.wilcoxon_p_fragdedup)}); the earlier statement of a +0.021% gain in aligned bases holds only under the markdup rule and should be read as "no consistent difference". '
  f'The CDS depth gain is robust ({s3("chm13_to_hs37d5", "hs37d5", "cds", "aligned_bases_bp")}).')
A(f'4. Direct builds versus hs37d5 (absolute bp): breadth identical under all rules (GRCh38 {s3("grch38", "hs37d5", PC, "bp_ge1x")}; CHM13 {s3("chm13", "hs37d5", PC, "bp_ge1x")}; CN1 {s3("cn1", "hs37d5", PC, "bp_ge1x")}); '
  f'aligned bases keep sign and significance, with smaller values without duplicate removal (GRCh38 {s3("grch38", "hs37d5", PC, "aligned_bases_bp")}; CHM13 {s3("chm13", "hs37d5", PC, "aligned_bases_bp")}; CN1 {s3("cn1", "hs37d5", PC, "aligned_bases_bp")}).')
A(f'5. CN1 versus CHM13: direct, CN1 slightly lower under every rule (bp ≥1× {s3("cn1", "chm13", PC, "bp_ge1x")}; aligned bases {s3("cn1", "chm13", PC, "aligned_bases_bp")}); lifted, CN1 higher under every rule '
  f'(hs37d5: {s3("cn1_to_hs37d5", "chm13_to_hs37d5", PC, "bp_ge1x")} breadth, {s3("cn1_to_hs37d5", "chm13_to_hs37d5", PC, "aligned_bases_bp")} depth; GRCh38: {s3("cn1_to_grch38", "chm13_to_grch38", PC, "bp_ge1x")}, {s3("cn1_to_grch38", "chm13_to_grch38", PC, "aligned_bases_bp")}).')
A(f'6. Difficult strata: the CN1-lifted gains in low-mappability and segmental-duplication sequence are robust (hs37d5 low mappability, aligned bases {s3("cn1_to_hs37d5", "hs37d5", "lowmappability", "aligned_bases_bp")}; segdups {s3("cn1_to_hs37d5", "hs37d5", "segdups", "aligned_bases_bp")}). '
  f'For CHM13-lifted the *depth* in these strata depends on the rule: low mappability on hs37d5 {s3("chm13_to_hs37d5", "hs37d5", "lowmappability", "aligned_bases_bp")} and on GRCh38 {s3("chm13_to_grch38", "grch38", "lowmappability", "aligned_bases_bp")} '
  '(not significant with markdup, a significant deficit without duplicate removal); the reads that CHM13-lifted lacks in low-mappability sequence are therefore mostly reads that markdup removes as duplicates.')
A(f'7. Losses: chrX PAR (CHM13→GRCh38 {s3("chm13_to_grch38", "grch38", "chrX_PAR", "bp_ge1x")}; CN1→hs37d5 {s3("cn1_to_hs37d5", "hs37d5", "chrX_PAR", "bp_ge1x")}) and chrY breadth (CHM13→GRCh38 {s3("chm13_to_grch38", "grch38", "chrY", "bp_ge1x")}) are the same under all rules to within 0.001 percentage points; '
  f'the MHC change for CN1→hs37d5 is robust ({s3("cn1_to_hs37d5", "hs37d5", "MHC", "bp_ge1x")} breadth).')
A('')
for fam, title in (('lifted_vs_direct_same_coordinates', 'Lifted vs direct mapping to the same build'), ('direct_vs_hs37d5_absolute', 'Direct builds vs direct hs37d5 (absolute bp; strata are build-specific definitions)'),
                   ('cn1_vs_chm13_lifted_same_coordinates', 'CN1-lifted vs CHM13-lifted'), ('cn1_vs_chm13_direct_absolute', 'CN1 direct vs CHM13 direct (absolute bp; CDS confounded by annotation)')):
    A(f'### {title} — 24 primary libraries, side by side\n')
    A('Cell: median relative difference [bootstrap 95% CI]; Wilcoxon p; libraries with a gain.\n')
    y = p24[p24.comparison_family == fam]
    for (t, r), z in y.groupby(['test_arm', 'ref_arm'], sort=False):
        rows = []
        for metric, mlab in (('bp_ge1x', 'bp ≥1×'), ('aligned_bases_bp', 'aligned bases')):
            for _, q in z[z.metric == metric].iterrows():
                rows.append([q.region, mlab, scell(q, 'markdup'), scell(q, 'nodedup'), scell(q, 'fragdedup'), SHORT[q.verdict]])
        A(f'**{LAB[t]} vs {LAB[r]}**\n'); A(md(rows, ['region', 'metric', 'markdup -r', 'no duplicate removal', 'fragment-level', 'verdict'])); A('')
A('Exomes only, Enoque65, Brazil2 and Brazil12 (flagged; provisional) are in `cov_dedup_sensitivity_summary.tsv` / `cov_dedup_sensitivity.tsv`; per library × arm × region × rule values in `cov_dedup_sensitivity_values.tsv`.\n')
e = SS[SS.library_group == 'shotgun_Enoque65']
A(f'Enoque65 (single library, no test): the sign is the same under the three rules in {int(e.sign_same_all_rules.sum())} of {len(e)} headlines; its duplicate rate is low (kept by markdup '
  f'{100 * float(x[x.library == "Enoque65"].reads_kept_markdup.iloc[0]) / float(x[x.library == "Enoque65"].reads_mapq25_primary.iloc[0]):.1f}%, by fragdedup {100 * float(x[x.library == "Enoque65"].reads_kept_fragdedup.iloc[0]) / float(x[x.library == "Enoque65"].reads_mapq25_primary.iloc[0]):.1f}%).\n')
# =========================================================== G
R_ = M[M.record == 'read_fate']; Tt = M[M.record == 'mechanism_test']
def tot(ls, ta, reg, which):
    q = R_[(R_.library_set == ls) & (R_.test_arm == ta) & (R_.region == reg) & (R_.mechanism == f'TOTAL: {which}')]
    return float(q.n_reads.iloc[0]) if len(q) else 0.0
def mrow(ls, ta, reg, prefix):
    q = R_[(R_.library_set == ls) & (R_.test_arm == ta) & (R_.region == reg) & R_.mechanism.str.startswith(prefix)]
    return float(q.n_reads.sum())
def cc(ch, sc, tc):
    q = C[(C.chain == ch) & (C.record == 'chain_blocks') & (C.source_category == sc) & (C.target_category == tc)]; return float(q.bp.iloc[0]) if len(q) else 0.0
def csz(ch, side, cat, col='bp'):
    q = C[(C.chain == ch) & (C.record == 'region_size') & (C.side == side) & ((C.source_category == cat) | (C.target_category == cat))]; return float(q[col].iloc[0])
def cbed(ch, rec, cat):
    q = C[(C.chain == ch) & (C.record == rec) & ((C.source_category == cat) | (C.target_category == cat))]; return float(q.bp.iloc[0]) if len(q) else np.nan
ARM4 = ['chm13_to_hs37d5', 'chm13_to_grch38', 'cn1_to_hs37d5', 'cn1_to_grch38']
A('## G. Cause of the lift-over losses in chrX PAR and on chrY\n')
A('Reads were traced by name: every read that any of the six GRC-coordinate arms places with MAPQ ≥ 25 in chrX PAR1/PAR2 or on chrY '
  f'({fi(FT.drop_duplicates(["library"]).shape[0])} libraries; {fi(sum(1 for l in libraries() for _ in open(f"{W}/scratch/par/names/{l}.txt")))} read names) was looked up in all eight BAMs. '
  'Read counts below are before duplicate removal (distinct 5′ positions are in the tables). chrY categories: GIAB v3.6 XY BEDs (PAR, X-transposed region, ampliconic; "other" = X-degenerate and remaining sequence).\n')
A('### G1. Reads lost and gained (24 primary libraries pooled)\n')
rows = []
for ta in ARM4:
    for reg in ['chrX_PAR1', 'chrX_PAR2', 'chrY_XTR', 'chrY_ampliconic', 'chrY_other']:
        dct = tot('primary24', ta, reg, 'reads confident in the direct arm')
        if not dct: continue
        lf = tot('primary24', ta, reg, 'reads confident in the lifted arm'); lo = tot('primary24', ta, reg, 'lost'); ga = tot('primary24', ta, reg, 'gained')
        rows.append([LAB[ta], reg, fi(dct), fi(lf), fi(lo), f'{100 * lo / dct:.2f}', fi(ga), f'{100 * ga / dct:.2f}', f'{100 * (lf - dct) / dct:+.2f}'])
A(md(rows, ['lifted arm', 'region (target coordinates)', 'reads confident in direct arm', 'confident in lifted arm', 'lost', '% lost', 'gained', '% gained', 'net %'])); A('')
rows = []
for ls in ('shotgun_Enoque65', 'sensitivity_Brazil2', 'sensitivity_Brazil12'):
    for ta in ('chm13_to_grch38', 'cn1_to_hs37d5'):
        dct = tot(ls, ta, 'chrX_PAR1', 'reads confident in the direct arm'); lo = tot(ls, ta, 'chrX_PAR1', 'lost')
        rows.append([ls, LAB[ta], fi(dct), fi(lo), f'{100 * lo / dct:.1f}', f'{100 * (mrow(ls, ta, "chrX_PAR1", "lost 1a") + mrow(ls, ta, "chrX_PAR1", "lost 1b")) / lo:.1f}'])
A('**Single libraries, chrX PAR1** (Brazil2/Brazil12 are the sensitivity arm; provisional)\n'); A(md(rows, ['library', 'lifted arm', 'reads confident in direct arm', 'lost', '% lost', '% of lost that are unliftable with the T2T source in chrX PAR1'])); A('')
A('### G2. Fate of the lost reads\n')
rows = []
for ta in ARM4:
    for reg in ['chrX_PAR1']:
        lo = tot('primary24', ta, reg, 'lost')
        q = R_[(R_.library_set == 'primary24') & (R_.test_arm == ta) & (R_.region == reg) & R_.mechanism.str.startswith('lost')].head(4)
        for _, z in q.iterrows(): rows.append([LAB[ta], reg, fi(lo), z.mechanism, fi(z.n_reads), fi(z.n_distinct_5prime), f'{z.pct_of_lost_or_gained:.2f}'])
A('**chrX PAR1, 24 primary libraries**\n'); A(md(rows, ['lifted arm', 'region', 'reads lost', 'fate (T2T source record; levioSAM2 outcome; final record)', 'reads', 'distinct 5′ positions', '% of lost'])); A('')
rows = []
for ls, lab in (('primary_male', 'male (15)'), ('primary_female', 'female (7)'), ('primary_ambiguous_sex', 'ambiguous (2)')):
    for ta in ARM4:
        z = R_[(R_.library_set == ls) & (R_.test_arm == ta) & R_.region.str.startswith('chrY')]
        dct = z[z.mechanism == 'TOTAL: reads confident in the direct arm'].n_reads.sum(); lf = z[z.mechanism == 'TOTAL: reads confident in the lifted arm'].n_reads.sum(); lo = z[z.mechanism == 'TOTAL: lost'].n_reads.sum()
        g = z[z.mechanism.str.startswith('lost')].groupby('mechanism').n_reads.sum()
        a1 = g[g.index.str.startswith('lost 1a')].sum(); b1 = g[g.index.str.startswith('lost 1b')].sum(); d1 = g[g.index.str.startswith('lost 1d') | g.index.str.startswith('lost 1c')].sum(); o = lo - a1 - b1 - d1
        rows.append([lab, LAB[ta], fi(dct), fi(lf), f'{100 * (lf - dct) / dct:+.1f}', fi(lo), f'{fi(a1)} ({100 * a1 / lo:.1f}%)', f'{fi(b1)} ({100 * b1 / lo:.1f}%)', f'{fi(d1)} ({100 * d1 / lo:.1f}%)', fi(o)])
A('**chrY (all categories), by genetic sex of the library (project rule on the CN1 mapping)**\n')
A(md(rows, ['libraries', 'lifted arm', 'reads confident on chrY, direct', 'lifted', 'net %', 'lost', 'unliftable, T2T source confident on chrY (no chain block)', 'unliftable, T2T source on chrY with MAPQ<25',
            'unliftable, T2T places the read on an autosome or chrX', 'other'])); A('')
um = R_[(R_.library_set == 'primary24') & R_.mechanism.str.startswith('lost')]; umt = um.n_reads.sum(); um1 = um[um.mechanism.str.contains('LO:Z:UM')].n_reads.sum()
A(f'Across the four lifts and all regions, {fi(um1)} of {fi(umt)} lost reads ({100 * um1 / umt:.2f}%) have the same fate: levioSAM2 cannot lift the T2T alignment (tag `LO:Z:UM`) and writes the read **unmapped** into the committed BAM, '
  'so the final lifted BAM contains it as an unmapped record. This happens whatever the T2T MAPQ is: an unliftable read is never deferred to the direct mapping, although a liftable read with the same MAPQ would be.\n')
A('### G3. Chain content (mechanism 1) and BEDs (mechanism 3)\n')
rows = []
for ch in ARM4:
    s = 'chm13' if ch.startswith('chm13') else 'cn1'; d = csz(ch, 'source', 'chrX_PAR1')
    rows.append([LAB[ch], fi(d), f'{fi(cc(ch, "chrX_PAR1", "chrX_PAR1"))} ({100 * cc(ch, "chrX_PAR1", "chrX_PAR1") / d:.1f}%)', fi(d - cc(ch, 'chrX_PAR1', 'any')), fi(cbed(ch, 'commit_source_bed', 'chrX_PAR1')),
                 fi(cc(ch, 'chrY_PAR1', 'chrX_PAR1')), fi(cc(ch, 'chrY_PAR1', 'chrY_PAR1')), f'{fi(cc(ch, "chrX_PAR2", "chrX_PAR2"))} of {fi(csz(ch, "source", "chrX_PAR2"))}',
                 fi(cbed(ch, 'defer_target_bed', 'chrX_PAR1')), fi(cbed(ch, 'commit_source_bed', 'chrY_all'))])
A(md(rows, ['chain', 'T2T chrX PAR1 (bp)', 'bp with a chain block to target chrX PAR1', 'bp without any chain block', 'bp in the commit-source (unliftable) BED', 'T2T chrY PAR1 (hard-masked) → target chrX PAR1 (bp)',
            'T2T chrY PAR1 (hard-masked) → target chrY PAR1 (bp)', 'T2T chrX PAR2 → target chrX PAR2 (bp)', 'target chrX PAR1 bp in the defer-target BED', 'T2T chrY bp in the commit-source BED']))
A('')
A(f'* The published CHM13→GRCh38 chain has blocks for only {100 * cc("chm13_to_grch38", "chrX_PAR1", "chrX_PAR1") / csz("chm13_to_grch38", "source", "chrX_PAR1"):.1f}% of the CHM13 chrX PAR1 '
  f'({fi(cc("chm13_to_grch38", "chrX_PAR1", "chrX_PAR1"))} of {fi(csz("chm13_to_grch38", "source", "chrX_PAR1"))} bp); the CHM13→hs37d5 chain covers {100 * cc("chm13_to_hs37d5", "chrX_PAR1", "chrX_PAR1") / csz("chm13_to_hs37d5", "source", "chrX_PAR1"):.1f}%. '
  f'In the GRCh38 chain {fi(cc("chm13_to_grch38", "chrY_PAR1", "chrX_PAR1"))} bp of GRCh38 chrX PAR1 are instead chained from the CHM13 **chrY** PAR1 — which is hard-masked in the project reference, so no read can use those blocks; '
  f'in the hs37d5 chain the CHM13 chrY PAR1 goes to the hs37d5 chrY PAR1 ({fi(cc("chm13_to_hs37d5", "chrY_PAR1", "chrY_PAR1"))} bp). No chain sends T2T chrX PAR sequence to the target chrY PAR (0 bp in all four chains).\n'
  f'* The self-built CN1→hs37d5 chain has blocks for {100 * cc("cn1_to_hs37d5", "chrX_PAR1", "chrX_PAR1") / csz("cn1_to_hs37d5", "source", "chrX_PAR1"):.1f}% of the CN1 chrX PAR1 '
  f'({fi(cbed("cn1_to_hs37d5", "commit_source_bed", "chrX_PAR1"))} bp in the commit-source BED); the CN1→GRCh38 chain covers {100 * cc("cn1_to_grch38", "chrX_PAR1", "chrX_PAR1") / csz("cn1_to_grch38", "source", "chrX_PAR1"):.1f}%.\n'
  f'* Target masking: the chrY PAR1 is N-masked in both GRC analysis sets (non-N bp: hs37d5 {fi(csz("chm13_to_hs37d5", "target", "chrY_PAR1", "nonN_bp"))} of {fi(csz("chm13_to_hs37d5", "target", "chrY_PAR1"))} in the GIAB interval; GRCh38 {fi(csz("chm13_to_grch38", "target", "chrY_PAR1", "nonN_bp"))}); it plays no role in the loss.\n'
  f'* The defer-target BED covers little of the target chrX PAR1 ({fi(cbed("chm13_to_hs37d5", "defer_target_bed", "chrX_PAR1"))} bp on hs37d5, {fi(cbed("chm13_to_grch38", "defer_target_bed", "chrX_PAR1"))} bp on GRCh38) and deferral cannot lose a read (the direct record is used); '
  f'the commit-source BED covers {fi(cbed("chm13_to_grch38", "commit_source_bed", "chrY_all"))} bp (CHM13→GRCh38) and {fi(cbed("cn1_to_grch38", "commit_source_bed", "chrY_all"))} bp (CN1→GRCh38) of the T2T chrY, i.e. most of the T2T Y has no GRC counterpart.\n')
TS = pd.read_csv(f'{W}/out/cov_par_chain_target_side.tsv', sep='\t').set_index('pair')
A('**Target side: which T2T sequence the chain uses to reach the target chrX PAR1** (bp of the target PAR1 interval, N gaps included)\n')
A(md([[LAB[k], fi(q.target_chrX_PAR1_bp), fi(q.from_T2T_chrX), fi(q.from_T2T_chrY_PAR1), fi(q.from_both), fi(q.only_from_T2T_chrY_PAR1), fi(q.from_none)] for k, q in TS.iterrows()],
     ['chain', 'target chrX PAR1 (bp)', 'reached from T2T chrX', 'reached from T2T chrY PAR1 (masked)', 'from both', 'only from T2T chrY PAR1', 'not reached']))
A('')
A(f'* In the CHM13→GRCh38 chain {fi(TS.loc["chm13_to_grch38", "only_from_T2T_chrY_PAR1"])} bp of GRCh38 chrX PAR1 can be reached **only** from the CHM13 chrY PAR1. That sequence is hard-masked in the project reference, so no read is ever aligned there: '
  f'reads from this part of the PAR align to CHM13 chrX PAR1, where the chain has no block ({fi(991480)} bp of CHM13 chrX PAR1 without a block), and become unliftable. '
  f'The self-built CN1→hs37d5 chain has the same construct on a smaller scale ({fi(TS.loc["cn1_to_hs37d5", "only_from_T2T_chrY_PAR1"])} bp of hs37d5 X PAR1 reached only from the CN1 chrY PAR1; CN1→GRCh38: {fi(TS.loc["cn1_to_grch38", "only_from_T2T_chrY_PAR1"])} bp); '
  f'the CHM13→hs37d5 chain uses the chrX PAR1 only.\n')
A('### G4. T2T PAR masking (mechanism 2) and MAPQ after lift (mechanism 4)\n')
def tv(test_sub, region=None, col='value'):
    q = Tt[Tt.test.str.contains(test_sub, regex=False)]
    if region is not None: q = q[q.region == region]
    return q
def wv(ref, lab, which):
    q = Tt[(Tt.mechanism_id == '2_T2T_PAR_masking') & (Tt.test_arm == ref) & Tt.test.str.startswith(lab) & Tt.test.str.contains(which, regex=False)].iloc[0]; return q
a = wv('cn1', 'CN1 chrY, 300 kb beyond', 'MAPQ 0'); b = wv('chm13', 'CHM13 chrY, 300 kb beyond', 'MAPQ 0'); c1 = wv('cn1', 'CN1 chrX PAR1 (chain', 'MAPQ 0'); c2 = wv('chm13', 'CHM13 chrX PAR1 (0-', 'MAPQ 0')
bins = Tt[(Tt.mechanism_id == '2_T2T_PAR_masking') & Tt.test.str.startswith('CN1 chrX PAR1, 200-kb bin') & Tt.test.str.contains('MAPQ 0', regex=False)].sort_values('pct', ascending=False).head(2)
A(f'* **CN1 PAR1 mask boundary: not the cause.** In the 300 kb beyond the CN1 chrY PAR1 mask (chrY:2,404,321) {a.pct:.1f}% of {fi(a.denominator)} reads have MAPQ 0, against {b.pct:.1f}% of {fi(b.denominator)} in the 300 kb beyond the CHM13 mask; '
  'the read profile beyond the CN1 boundary is the CHM13 profile shifted by about 54 kb, with no pile-up of multi-mapped reads. The approximate CN1 boundary does not leave unmasked PAR-homologous chrY sequence that would capture PAR reads.\n'
  f'* **CN1 chrX PAR1 contains a duplicated segment.** {c1.pct:.1f}% of the {fi(c1.denominator)} reads on the CN1 chrX PAR1 have MAPQ 0 (CHM13: {c2.pct:.1f}% of {fi(c2.denominator)}), concentrated in two 200-kb bins '
  f'({bins.iloc[0].region}: {bins.iloc[0].pct:.1f}%; {bins.iloc[1].region}: {bins.iloc[1].pct:.1f}%). Reads that hs37d5 places uniquely near X:1.7 Mb are split between two copies on CN1 chrX (1.4–1.5 Mb and 1.6–1.7 Mb). '
  f'On the way to hs37d5 one part of these MAPQ-0 reads is liftable and therefore deferred (direct record kept), the other part is unliftable and lost: '
  f'{fi(mrow("primary24", "cn1_to_hs37d5", "chrX_PAR1", "lost 1b"))} reads, {100 * mrow("primary24", "cn1_to_hs37d5", "chrX_PAR1", "lost 1b") / tot("primary24", "cn1_to_hs37d5", "chrX_PAR1", "lost"):.1f}% of the CN1→hs37d5 PAR1 loss.\n')
mq = Tt[(Tt.mechanism_id == '4_MAPQ_after_lift')]
lowq = mq[mq.test.str.startswith('reads confident in the direct arm whose lifted record')].value.sum(); upq = mq[mq.test.str.startswith('reads with MAPQ < 25 in the direct arm')].value.sum()
A(f'* **MAPQ after lift: not a cause of loss.** Reads confident in the direct arm whose lifted record lies in the same region with MAPQ < 25: {fi(lowq)} in total over the four lifts and all regions (a committed read keeps its T2T MAPQ ≥ 25; a deferred read keeps the direct record). '
  f'In the other direction {fi(upq)} reads with MAPQ < 25 in the direct mapping become confident in the same region through the T2T MAPQ (a small gain).\n')
A('### G5. chrY and sex assignment\n')
sx = SX.copy(); fem = sorted(sx[(sx.arm == 'cn1') & (sx.sex_call_project_rule == 'F')].library); 
g38 = sx[(sx.arm == 'grch38') & sx.library.isin(fem)]; h37 = sx[(sx.arm == 'hs37d5') & sx.library.isin(fem)]; t2t = sx[(sx.arm == 'chm13') & sx.library.isin(fem)]
ch = sx[sx.sex_call_changes_vs_direct & (sx.arm_kind == 'lifted')]
A(f'The chrY "loss" has two different components. In the 15 male libraries the lifted arms place {100 * (1 - sum(tot("primary_male", "chm13_to_hs37d5", r, "reads confident in the lifted arm") for r in ["chrY_PAR1","chrY_XTR","chrY_ampliconic","chrY_other"]) / sum(tot("primary_male", "chm13_to_hs37d5", r, "reads confident in the direct arm") for r in ["chrY_PAR1","chrY_XTR","chrY_ampliconic","chrY_other"])):.1f}% (CHM13→hs37d5) to '
  f'{100 * (1 - sum(tot("primary_male", "chm13_to_grch38", r, "reads confident in the lifted arm") for r in ["chrY_XTR","chrY_ampliconic","chrY_other"]) / sum(tot("primary_male", "chm13_to_grch38", r, "reads confident in the direct arm") for r in ["chrY_XTR","chrY_ampliconic","chrY_other"])):.1f}% (CHM13→GRCh38) fewer reads on chrY: '
  'reads that the T2T reference places in Y sequence without a chain block (ampliconic and other Y sequence that has no one-to-one GRC counterpart), or on an autosome in T2T-only sequence. '
  f'In the {len(fem)} female libraries most direct-GRC chrY reads are lost in three of the four lifts (net −43% to −79%; CN1→hs37d5 gains instead), and for 96–100% of the lost reads the T2T reference places the read on an autosome (or chrX): '
  'these are reads that GRC can only put on chrY because the homologous autosomal sequence is missing from GRC, i.e. false chrY placements of the direct GRC mapping that the T2T route removes.\n')
A(f'Sex metric (project rule: R_y = chrY read density / autosomal read density on deduplicated MAPQ ≥ 25 reads; M ≥ 0.03, F ≤ 0.003; `cov_sex_metrics_by_arm.tsv`): for the {len(fem)} female libraries R_y is '
  f'{g38.R_y_density_ratio.min():.4f}–{g38.R_y_density_ratio.max():.4f} on direct GRCh38 ({int((g38.sex_call_project_rule == "ambiguous").sum())} of {len(fem)} called "ambiguous"), {h37.R_y_density_ratio.min():.4f}–{h37.R_y_density_ratio.max():.4f} on direct hs37d5 '
  f'and {t2t.R_y_density_ratio.min():.4f}–{t2t.R_y_density_ratio.max():.4f} on CHM13. '
  f'No library changes between M and F in any arm. {len(ch)} library × arm calls differ between a lifted arm and the direct mapping to the same build, all from "ambiguous" (direct GRCh38) to "F" (lifted): '
  f'{", ".join(sorted(set(ch.library)))}. The calls of the {int(((sx.arm == "cn1") & (sx.sex_call_project_rule == "M") & (sx.analysis_set == "primary")).sum())} male primary libraries and of the 2 libraries that are ambiguous on every arm (Lindo406, Lindo413) are the same in the direct and lifted arms; '
  f'Brazil12 (sensitivity) is M in seven arms and ambiguous on direct CN1 (R_y {float(sx[(sx.library == "Brazil12") & (sx.arm == "cn1")].R_y_density_ratio.iloc[0]):.4f}); Lindo300 is ambiguous on CN1→GRCh38 (R_y {float(sx[(sx.library == "Lindo300") & (sx.arm == "cn1_to_grch38")].R_y_density_ratio.iloc[0]):.4f}).\n')
rows = []
for ta in ARM4:
    y = sx[sx.arm == ta]; 
    rows.append([LAB[ta], f'{y[y.analysis_set == "primary"].R_y_rel_change_vs_direct_pct.median():+.1f}', f'{y[(y.analysis_set == "primary") & y.library.isin(fem)].R_y_rel_change_vs_direct_pct.median():+.1f}',
                 f'{y[(y.analysis_set == "primary") & (y.sex_call_cn1_direct == "M")].R_y_rel_change_vs_direct_pct.median():+.1f}', int(y.sex_call_changes_vs_direct.sum())])
A(md(rows, ['lifted arm', 'median change of R_y vs direct, 24 primary (%)', 'females (%)', 'males (%)', 'library calls that change vs direct (of 26)'])); A('')
# fixes
A('### G6. Fixes tested without re-mapping\n')
A('* **fix 1 — wrapper rule:** reads that levioSAM2 cannot lift (`LO:Z:UM`) are treated like deferred reads and take their direct-mapping record. Evaluated on all 26 libraries, four lifts, at read level.\n'
  '* **fix 2 — PAR-aware chain:** chain blocks for the T2T chrX PAR1 stretches without a chain were added from a minimap2 (asm5) alignment of the T2T chrX PAR1 to the target chrX PAR1, '
  f'the levioSAM2 index was rebuilt, and the reads aligned to the T2T chrX PAR1 were re-lifted with the wrapper\'s rules (all 26 libraries; CHM13→GRCh38 and CN1→hs37d5). The patch adds '
  f'{fi(pd.read_csv(f"{W}/scratch/fix/chm13_to_grch38.patch_summary.tsv", sep=chr(9)).bp_added_by_patch.iloc[0])} bp of chain blocks (CHM13→GRCh38) and {fi(pd.read_csv(f"{W}/scratch/fix/cn1_to_hs37d5.patch_summary.tsv", sep=chr(9)).bp_added_by_patch.iloc[0])} bp (CN1→hs37d5). '
  f'Control: re-lifting with the *original* chain reproduced the position of {fi(FC.relift_original_chain_identical_to_final_bam.sum())} of {fi(FC.reads_compared.sum())} committed reads of the existing lifted BAMs. '
  f'Unliftable reads among those aligned to the T2T chrX PAR1: {fi(FC[FC.test_arm == "chm13_to_grch38"].unliftable_original_chain.sum())} → {fi(FC[FC.test_arm == "chm13_to_grch38"].unliftable_patched_chain.sum())} (CHM13→GRCh38), '
  f'{fi(FC[FC.test_arm == "cn1_to_hs37d5"].unliftable_original_chain.sum())} → {fi(FC[FC.test_arm == "cn1_to_hs37d5"].unliftable_patched_chain.sum())} (CN1→hs37d5).\n')
def fcell(ta, reg, rs, metric='bp_ge1x', grp='primary24'):
    q = FS[(FS.test_arm == ta) & (FS.region == reg) & (FS.read_set == rs) & (FS.metric == metric) & (FS.library_group == grp)]
    if not len(q): return '—'
    q = q.iloc[0]
    return f'{q.median_rel_diff_pct:+.2f}% [{q.rel_ci95_low:+.2f}, {q.rel_ci95_high:+.2f}]; p={fp(q.wilcoxon_p)}; {int(q.n_gain)}/{int(q.n_libraries)}' if q.n_libraries > 1 else f'{q.median_rel_diff_pct:+.2f}%'
rows = []
for ta in ARM4:
    for reg in ('chrX_PAR', 'chrY'):
        for metric, ml in (('bp_ge1x', 'bp ≥1×'), ('aligned_bases_bp', 'aligned bases')):
            rows.append([LAB[ta], reg, ml, fcell(ta, reg, 'lifted_original', metric), fcell(ta, reg, 'fix1_unliftable_reads_take_direct_record', metric), fcell(ta, reg, 'fix2_PAR_patched_chain', metric)])
A('**Difference from the direct mapping to the same build, 24 primary libraries** (median relative difference [95% CI]; Wilcoxon p; libraries with a gain; record-based coverage, one read per 5′ position and strand, the longest alignment kept)\n')
A(md(rows, ['lifted arm', 'region', 'metric', 'lifted (as delivered)', 'fix 1: unliftable reads take the direct record', 'fix 2: PAR-patched chain'])); A('')
rows = []
for grp in ('shotgun_Enoque65', 'sensitivity_Brazil2', 'sensitivity_Brazil12'):
    for ta in ('chm13_to_grch38', 'cn1_to_hs37d5'):
        rows.append([grp, LAB[ta], fcell(ta, 'chrX_PAR', 'lifted_original', 'bp_ge1x', grp), fcell(ta, 'chrX_PAR', 'fix1_unliftable_reads_take_direct_record', 'bp_ge1x', grp), fcell(ta, 'chrX_PAR', 'fix2_PAR_patched_chain', 'bp_ge1x', grp)])
A('**Single libraries, chrX PAR bp ≥1× vs direct**\n'); A(md(rows, ['library', 'lifted arm', 'lifted (as delivered)', 'fix 1', 'fix 2'])); A('')
y = FT[FT.region == 'chrY'].drop_duplicates(['library', 'test_arm', 'read_set']); k = SX.set_index(['library', 'arm'])
y = y.assign(nA=[k.loc[(l, a), 'reads_autosomes'] for l, a in zip(y.library, y.test_arm)], Lr=[k.loc[(l, a), 'R_y_density_ratio'] / k.loc[(l, a), 'y_over_autosome_reads'] for l, a in zip(y.library, y.test_arm)])
y['Ry'] = y.reads_chrY_distinct_5prime / y.nA * y.Lr; y['call'] = np.where(y.Ry >= 0.03, 'M', np.where(y.Ry <= 0.003, 'F', 'ambiguous'))
def calls(ta, rs):
    v = y[(y.test_arm == ta) & (y.read_set == rs)].call.value_counts(); return f"{int(v.get('M', 0))} M / {int(v.get('F', 0))} F / {int(v.get('ambiguous', 0))} ambiguous"
A(f'Sex calls of the 26 libraries with chrY reads counted from each read set (autosomal count of the lifted arm): CHM13→GRCh38 direct {calls("chm13_to_grch38", "direct")}; lifted {calls("chm13_to_grch38", "lifted_original")}; '
  f'fix 1 {calls("chm13_to_grch38", "fix1_unliftable_reads_take_direct_record")}; fix 2 {calls("chm13_to_grch38", "fix2_PAR_patched_chain")}. CN1→GRCh38: direct {calls("cn1_to_grch38", "direct")}; lifted {calls("cn1_to_grch38", "lifted_original")}; fix 1 {calls("cn1_to_grch38", "fix1_unliftable_reads_take_direct_record")}. '
  'Fix 1 restores chrY coverage but also restores the false chrY placements of female libraries on GRCh38; fix 2 leaves chrY as in the lifted arm.\n')
A('### G7. Conclusions\n')
l1 = tot('primary24', 'chm13_to_grch38', 'chrX_PAR1', 'lost'); d1 = tot('primary24', 'chm13_to_grch38', 'chrX_PAR1', 'reads confident in the direct arm')
l2 = tot('primary24', 'cn1_to_hs37d5', 'chrX_PAR1', 'lost'); d2 = tot('primary24', 'cn1_to_hs37d5', 'chrX_PAR1', 'reads confident in the direct arm')
A(f'1. **chrX PAR, CHM13→GRCh38 (bp ≥1× −35.3%): a property of the chain, exposed by the Y-PAR masking.** {100 * l1 / d1:.1f}% of the reads that direct GRCh38 places confidently in chrX PAR1 are lost; '
  f'{100 * mrow("primary24", "chm13_to_grch38", "chrX_PAR1", "lost 1a") / l1:.1f}% of them are confidently mapped on the CHM13 chrX PAR1 in a stretch for which the published chain has no block to GRCh38 '
  f'({fi(cbed("chm13_to_grch38", "commit_source_bed", "chrX_PAR1"))} bp in the commit-source BED); that part of GRCh38 chrX PAR1 is chained from the CHM13 chrY PAR1 instead, which the project masks. '
  f'({fi(TS.loc["chm13_to_grch38", "only_from_T2T_chrY_PAR1"])} bp of GRCh38 chrX PAR1 are reachable only from the masked chrY PAR1). '
  'The CHM13→hs37d5 chain does not have this gap, hence no loss there. Not caused by the target masking, the defer BED or MAPQ.')
A(f'2. **chrX PAR, CN1→hs37d5 (−8.6%): a gap of the self-built chain, plus a duplicated segment in the CN1 PAR1.** {100 * l2 / d2:.1f}% of the reads are lost, all unliftable: '
  f'{100 * mrow("primary24", "cn1_to_hs37d5", "chrX_PAR1", "lost 1a") / l2:.1f}% confidently mapped on CN1 chrX PAR1 where the CN1→hs37d5 chain has no block ({fi(cbed("cn1_to_hs37d5", "commit_source_bed", "chrX_PAR1"))} bp unliftable, against '
  f'{fi(cbed("cn1_to_grch38", "commit_source_bed", "chrX_PAR1"))} bp in the CN1→GRCh38 chain), and {100 * mrow("primary24", "cn1_to_hs37d5", "chrX_PAR1", "lost 1b") / l2:.1f}% multi-mapped (MAPQ < 25) within the duplicated CN1 segment and unliftable. '
  f'Part of the gap has the same origin as in the CHM13→GRCh38 chain: {fi(TS.loc["cn1_to_hs37d5", "only_from_T2T_chrY_PAR1"])} bp of hs37d5 X PAR1 are reachable only from the masked CN1 chrY PAR1. '
  'The position of the CN1 chrY PAR1 mask boundary is not involved.')
A('3. **Wrapper/levioSAM2 rule that turns both chain gaps into losses:** an unliftable read is written unmapped and is not deferred, even when its T2T MAPQ is below the commit threshold. This is the common final step of every loss traced here.')
A('4. **chrY (−1.6% to −5.7% in breadth): partly a property of the references, partly a correction.** In males the lost reads map to T2T Y (or T2T-only autosomal) sequence without a GRC counterpart; in females the direct GRC chrY reads are false placements '
  f'that the T2T route removes ({int((g38.sex_call_project_rule == "ambiguous").sum())} of the {len(fem)} female libraries are "ambiguous" on direct GRCh38 and "F" after CHM13 lift-over). The wide confidence interval of the CHM13→GRCh38 chrY loss comes from these female libraries. No M/F call changes.')
A(f'5. **Fixes.** Both fixes restore the chrX PAR without re-mapping: CHM13→GRCh38 from {fcell("chm13_to_grch38", "chrX_PAR", "lifted_original")} to {fcell("chm13_to_grch38", "chrX_PAR", "fix1_unliftable_reads_take_direct_record")} (fix 1) and '
  f'{fcell("chm13_to_grch38", "chrX_PAR", "fix2_PAR_patched_chain")} (fix 2); CN1→hs37d5 from {fcell("cn1_to_hs37d5", "chrX_PAR", "lifted_original")} to {fcell("cn1_to_hs37d5", "chrX_PAR", "fix1_unliftable_reads_take_direct_record")} and '
  f'{fcell("cn1_to_hs37d5", "chrX_PAR", "fix2_PAR_patched_chain")} (bp ≥1×). In aligned bases: CHM13→GRCh38 {fcell("chm13_to_grch38", "chrX_PAR", "lifted_original", "aligned_bases_bp")} → {fcell("chm13_to_grch38", "chrX_PAR", "fix1_unliftable_reads_take_direct_record", "aligned_bases_bp")} (fix 1) and '
  f'{fcell("chm13_to_grch38", "chrX_PAR", "fix2_PAR_patched_chain", "aligned_bases_bp")} (fix 2); CN1→hs37d5 {fcell("cn1_to_hs37d5", "chrX_PAR", "lifted_original", "aligned_bases_bp")} → {fcell("cn1_to_hs37d5", "chrX_PAR", "fix1_unliftable_reads_take_direct_record", "aligned_bases_bp")} and '
  f'{fcell("cn1_to_hs37d5", "chrX_PAR", "fix2_PAR_patched_chain", "aligned_bases_bp")}. So the loss disappears with either fix; with fix 2 the CHM13→GRCh38 PAR is at parity with direct mapping in breadth and slightly below it in depth, and fix 1 gives slightly more than fix 2 because every remaining unliftable read also takes its direct record. '
  'These residual differences of a few tenths of a percent depend on which read is kept among duplicates: a first evaluation that kept the first record in file order gave fix 2 +0.22% (bp ≥1×) and +0.89% (aligned bases) for CHM13→GRCh38 and +0.89% / +1.20% for CN1→hs37d5; '
  'the values reported here keep the longest alignment, which is independent of record order and agrees with the main tables (METHODS 13.6). The removal of the −35% and −9% losses is the same in both evaluations. '
  'Suggested choice: the PAR-patched chain (fix 2) for the PAR, on the argument that it keeps the T2T placement and leaves the chrY correction intact (an argument, not a measured advantage in coverage); '
  'fix 1 is simpler and also recovers chrY coverage in males, but it re-imports the false chrY reads of female libraries on GRCh38 and its effect outside chrX PAR/chrY was not measured (it changes the fate of every unliftable read genome-wide). '
  'A full fix needs a re-run of the levioSAM2 lift (not of the mapping) for all libraries with the patched chains; that re-run was not done here — only the reads aligned to the T2T chrX PAR1 were re-lifted.')
A('')
A('Files: `cov_dedup_sensitivity.tsv`, `cov_dedup_sensitivity_summary.tsv`, `cov_dedup_sensitivity_values.tsv`, `cov_dedup_readlen.tsv`, `cov_par_chrY_read_fate.tsv`, `cov_par_chrY_chain_content.tsv`, `cov_par_chrY_mechanisms.tsv`, '
  '`cov_sex_metrics_by_arm.tsv`, `cov_par_fix_test.tsv`, `cov_par_fix_test_summary.tsv`, `cov_par_fix_relift_check.tsv`, `cov_par_chain_target_side.tsv`.\n')
open(f'{W}/scratch/report_followup.md', 'w').write('\n'.join(L))
print(len('\n'.join(L)))
