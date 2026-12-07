#!/usr/bin/env python
"""Derive figure data (fig_data/), workbook sheet tables (wb/), synthesis tables and the manuscript number
dictionary (numbers/N_all.json) from the result tables under tables/.

This file is the ordered record of the analysis cells that were run interactively when the paper was assembled
(cells that only copied tables out of the artifact store, wrote R scripts or wrote the manuscript template are left
out). Exploratory print statements are kept. Run from the repository root:  python derive/01_derive_tables_and_numbers.py > logs/derive.log   (or: make derive)
"""

import os
for _d in ('fig_data', 'wb', 'numbers', 'logs'): os.makedirs(_d, exist_ok=True)

# %% cell 132: Locating MHC table artifacts
import json, os, shutil
import numpy as np
import pandas as pd


# %% cell 137: Loading MHC tables into workspace
ps = pd.read_csv('tables/mhc/mhc_paired_stats.tsv', sep='\t')
ra = pd.read_csv('tables/mhc/mhc_region_by_arm.tsv', sep='\t')
dq = pd.read_csv('tables/mhc/mhc_dqa1_table4_by_arm.tsv', sep='\t')


# %% cell 143: Loading pipeline survey tables and structure map
sv = pd.read_csv('tables/pipe/pipe_survey.tsv', sep='\t')


# %% cell 155: Loading coverage tables into workspace
ps = pd.read_csv('tables/cov/cov_paired_stats.tsv', sep='\t')


# %% cell 163: Inspecting coverage strata and new-region tables
cs = pd.read_csv('tables/cov/cov_strata.tsv', sep='\t'); print(cs.shape, cs.columns.tolist()); print(cs.head(2).T.to_string())
print(cs.arm.unique(), cs.library.nunique()); print(sorted(cs.region.unique()))
ncs = pd.read_csv('tables/existing/newregions__chm13_class_summary.tsv', sep='\t'); print(ncs.head(12).to_string()); print(ncs.status.unique(), ncs.seq_class.unique())
sv = pd.read_csv('tables/pipe/pipe_survey.tsv', sep='\t')
print(sv[['pipeline_or_convention','chm13_status','supports_any_fasta','ships_and_tests_chm13','liftover_stage','pangenome_graph_option','default_mapper']].to_string(max_colwidth=70))

# %% cell 180: Copying simulation tables into workspace


# %% cell 184: Extracting coverage stratum effects for figures
ps = pd.read_csv('tables/cov/cov_paired_stats.tsv', sep='\t')
print(ps.coordinate_mode.unique(), ps.region_set.unique())
print(ps[['test_arm','ref_arm']].drop_duplicates().to_string())
regs = ['genome_chr1_22XY','cds','notdifficult','alldifficult','segdups','lowmappability','tandemrepeats_homopolymers','gc_lt25_or_gt65','cds_x_segdups','cds_x_lowmappability','MHC','KIR','VDJ','chrX_PAR','false_dup_correct_copy','false_dup_incorrect_copy','collapsed_dup_FP','cmrg_gene_spans']
q = ps[(ps.metric=='bp_ge1x')&(ps.library_group=='primary24')&(ps.coordinate_mode=='same_coordinates')]
print(sorted(q.region.unique())[:80])

# %% cell 186: Building tidy figure data for coverage panels
os.makedirs('fig_data', exist_ok=True)
lab = {'primary_chr1-22_X_Y':'Genome (chr1–22, X, Y)','cds':'CDS','notdifficult':'Not difficult','segdups':'Segmental duplications',
       'lowmappability':'Low mappability','cds_x_segdups':'CDS ∩ segdups','cds_x_lowmappability':'CDS ∩ low mappability',
       'tandemrepeats_homopolymers':'Tandem repeats/homopolymers','gc_lt25_or_gt65':'Extreme GC','MHC':'MHC','KIR':'KIR','chrX_PAR':'chrX PAR','chrY':'chrY',
       'cmrg_gene_spans':'CMRG genes','false_dup_correct_copy':'GRCh38 false dup. (correct copy)','collapsed_dup_FP':'GRCh38 collapsed dup.'}
armlab = {'chm13_to_hs37d5':'CHM13 → GRCh37','cn1_to_hs37d5':'CN1 → GRCh37','chm13_to_grch38':'CHM13 → GRCh38','cn1_to_grch38':'CN1 → GRCh38'}
q = ps[(ps.metric=='bp_ge1x')&(ps.library_group=='primary24')&(ps.coordinate_mode=='same_coordinates')&ps.test_arm.isin(armlab)&ps.ref_arm.isin(['hs37d5','grch38'])&ps.region.isin(lab)]
q = q.assign(region_label=q.region.map(lab), arm_label=q.test_arm.map(armlab), lifted_from=q.test_arm.str.split('_').str[0].map({'chm13':'T2T-CHM13','cn1':'T2T-CN1'}), target=q.ref_arm.map({'hs37d5':'GRCh37','grch38':'GRCh38'}))
cols=['region','region_label','test_arm','arm_label','lifted_from','target','n_libraries','median_rel_diff_pct','rel_ci95_low','rel_ci95_high','wilcoxon_p','wilcoxon_p_bh','n_gain','n_loss','n_tie','median_test','median_ref']
q[cols].to_csv('fig_data/cov_lift_strata_breadth.tsv', sep='\t', index=False)
print(q[['region_label','arm_label','median_rel_diff_pct','rel_ci95_low','rel_ci95_high','n_gain','wilcoxon_p_bh']].sort_values(['region_label','arm_label']).to_string(index=False))
# direct builds absolute bp vs hs37d5 genome
d = ps[(ps.metric.isin(['bp_ge1x','aligned_bases_bp']))&(ps.library_group=='primary24')&(ps.region.isin(['primary_chr1-22_X_Y']))&(ps.coordinate_mode!='same_coordinates')]
print(d[['test_arm','ref_arm','coordinate_mode','metric','median_rel_diff_pct','rel_ci95_low','rel_ci95_high','n_gain']].to_string(index=False))

# %% cell 188: Checking simulated accuracy of lifted reads by stratum
sp = pd.read_csv('tables/sim/sim_mapping_paired.tsv', sep='\t')
print(sp.simulator.unique(), sp.length_profile.unique(), sp.damage_level.unique(), sp.read_set.unique(), sp.coord.unique(), sp.mapq_min.unique())
print(sorted(sp.stratum.unique()))
k = sp[(sp.simulator=='gargammel')&(sp.damage_level=='user_like')&(sp.read_set=='gw')&(sp.coord=='hs37d5')&(sp.mapq_min==25)]
print(k[['stratum','lifted_arm','n_reads','sens_direct_pct','sens_lifted_pct','delta_sensitivity_pp','delta_ci95_lo_pp','delta_ci95_hi_pp','error_rate_direct_pct','error_rate_lifted_pct']].to_string(index=False))

# %% cell 190: Tabulating simulated accuracy by stratum
k = sp[(sp.simulator=='gargammel')&(sp.damage_level=='user')&(sp.read_set=='gw')&(sp.coord=='hs37d5')&(sp.mapq_min==25)]
print(k.length_profile.unique())
show = ['all','contig_primary_1_22_X','notdifficult','cds','segdups','lowmappability','MHC','KIR','chrX_PAR','cmrg_genes','CMRG_falselyduplicatedgenes','contig_hs37d5_decoy','tandemrepeats_homopolymers','gc_lt25_or_gt65']
k2 = k[k.stratum.isin(show)][['stratum','lifted_arm','n_reads','sens_direct_pct','sens_lifted_pct','delta_sensitivity_pp','delta_ci95_lo_pp','delta_ci95_hi_pp','error_rate_direct_pct','error_rate_lifted_pct']]
print(k2.sort_values(['stratum','lifted_arm']).to_string(index=False))

# %% cell 192: Computing correct vs incorrect read gains per stratum
sb = pd.read_csv('tables/sim/sim_mapping_by_stratum.tsv', sep='\t'); print(sb.columns.tolist())
k = sb[(sb.simulator=='gargammel')&(sb.damage_level=='user')&(sb.read_set=='gw')&(sb.coord=='hs37d5')&(sb.mapq_min==25)&(~sb.arm.str.contains('Slifted'))]
print(k.arm.unique())
st = ['contig_primary_1_22_X','notdifficult','cds','segdups','lowmappability','MHC','KIR','chrX_PAR','cmrg_genes','gc_lt25_or_gt65','tandemrepeats_homopolymers','contig_hs37d5_decoy']
k = k[k.stratum.isin(st)]
piv = k.pivot_table(index='stratum', columns='arm', values=['n_correct','n_incorrect'], aggfunc='first')
print(piv.to_string())

# %% cell 198: Preparing simulation figure data
ds = pd.read_csv('tables/sim/sim_depth_series.tsv', sep='\t')
print(ds.ancientiser.unique(), ds.damage_level.unique(), ds.coord.unique(), ds.arm.unique(), ds.depth_label.unique(), ds.callset.unique(), ds.truthset.unique(), ds.vtype.unique(), ds.match_level.unique(), ds.stratum.unique()[:10])
q = ds[(ds.ancientiser=='gargammel')&(ds.stratum=='all')&(ds.vtype.isin(['SNV+indel','all','snv_indel']))]
print(q.vtype.unique())
q = ds[(ds.ancientiser=='gargammel')&(ds.stratum=='all')&(ds.truthset==ds.truthset.unique()[0])&(ds.match_level=='allele')&(ds.callset=='qual30')&(ds.coord=='hs37d5')]
print(q[['damage_level','arm','depth_label','vtype','mean_target_depth_x','recall','precision','rel_change_errors_vs_direct_pct','rel_change_ci95_lo_pct','rel_change_ci95_hi_pct']].to_string(index=False))

# %% cell 200: Extracting depth series for figure
q = ds[(ds.stratum=='all')&(ds.truthset=='v4.2.1_x_cds50')&(ds.match_level=='allele')&(ds.vtype=='SNV+INDEL')&(ds.callset.isin(['qual30','projectqc_nodepth']))]
print(q.groupby(['ancientiser','damage_level','coord']).size())
f = q[q.ancientiser.isin(['gargammel','gargammel_25pct_pairs'])]
f = f[['ancientiser','damage_level','coord','arm','callset','depth_label','mean_target_depth_x','recall','precision','f1','errors_fp_plus_fn','rel_change_errors_vs_direct_pct','rel_change_ci95_lo_pct','rel_change_ci95_hi_pct','fn','fp','d_fp_vs_direct','d_fn_vs_direct']]
f.to_csv('fig_data/sim_s2_depth_series.tsv', sep='\t', index=False)
print(f[(f.callset=='qual30')&(f.arm!='direct_hs37d5')&(f.coord=='hs37d5')].to_string(index=False))

# %% cell 202: Writing tidy figure data for remaining panels
import numpy as np
# (b) divergence
# Divergence on reads confident (MAPQ>=25) in all four references after 5'-position duplicate removal on hs37d5,
# all such reads per library; 95% CI from a 1-Mb block bootstrap (analysis/review_checks). Replaces the earlier
# 300,000-read, non-deduplicated design (tables/existing/full__pooled_paired.tsv).
rv = pd.read_csv('analysis/review_checks/tables/review_divergence_per_library.tsv', sep='\t')
pp = rv[rv.set == 'dedup_5p_hs37d5'].rename(columns={'n': 'paired_reads', 'rel': 'rel_change_pct', 'rel_lo_block': 'ci95_low', 'rel_hi_block': 'ci95_high'})
pp = pp.assign(set='primary_raw')[['sample', 'set', 'reference', 'baseline', 'metric', 'paired_reads', 'rel_change_pct', 'ci95_low', 'ci95_high', 'rel_lo_naive', 'rel_hi_naive']]
pp.to_csv('fig_data/divergence_paired.tsv', sep='\t', index=False)
# per-sample set label
sps = pd.read_csv('tables/existing/full__summary_per_sample.tsv', sep='\t')[['sample','set']]
sps.to_csv('fig_data/library_sets.tsv', sep='\t', index=False)
# (d) sim correct/incorrect gains per stratum
sb = pd.read_csv('tables/sim/sim_mapping_by_stratum.tsv', sep='\t')
k = sb[(sb.simulator=='gargammel')&(sb.read_set=='gw')&(sb.mapq_min==25)&(~sb.arm.str.contains('Slifted'))&(sb.read_length_bin_bp.astype(str).isin(['all','nan']) if 'read_length_bin_bp' in sb else True)]
print(sb.read_length_bin_bp.unique()[:10])
k = sb[(sb.simulator=='gargammel')&(sb.read_set=='gw')&(sb.mapq_min==25)&(~sb.arm.str.contains('Slifted'))&(sb.read_length_bin_bp=='all')]
rows=[]
for (lp,dl,coord,st), g in k.groupby(['length_profile','damage_level','coord','stratum']):
    d = g[g.arm.str.startswith('direct')]
    if d.empty: continue
    d = d.iloc[0]
    for _, a in g[~g.arm.str.startswith('direct')].iterrows():
        rows.append(dict(length_profile=lp, damage_level=dl, coord=coord, stratum=st, arm=a.arm, n_reads=a.n_reads,
                         correct_direct=d.n_correct, correct_lifted=a.n_correct, incorrect_direct=d.n_incorrect, incorrect_lifted=a.n_incorrect,
                         d_correct=a.n_correct-d.n_correct, d_incorrect=a.n_incorrect-d.n_incorrect))
sg = pd.DataFrame(rows); sg.to_csv('fig_data/sim_stratum_correct_incorrect.tsv', sep='\t', index=False)
print(sg[(sg.damage_level=='user')&(sg.coord=='hs37d5')&sg.stratum.isin(['notdifficult','cds','segdups','lowmappability','MHC','cmrg_genes','chrX_PAR','contig_primary_1_22_X'])].to_string(index=False))

# %% cell 204: Preparing new-sequence, MHC and pipeline figure data
# (f) new sequence: CHM13 and CN1 class summaries
for b in ['chm13','cn1']:
    c = pd.read_csv(f'tables/existing/newregions__{b}_class_summary.tsv', sep='\t'); c['reference']=b; c.to_csv(f'fig_data/newseq_class_{b}.tsv', sep='\t', index=False)
c = pd.read_csv('tables/existing/newregions__cn1_class_summary.tsv', sep='\t'); print(c.to_string(index=False))
nseq = pd.read_csv('tables/existing/full__pooled_newseq.tsv', sep='\t'); nseq.to_csv('fig_data/newseq_per_library.tsv', sep='\t', index=False)
print(nseq.region_set.unique())
# (g) MHC genes
nd = pd.read_csv('tables/mhc/mhc_nodefer_region_gene.tsv', sep='\t'); print(nd.shape, nd.columns.tolist()); print(nd.head(3).T)
dq = pd.read_csv('tables/mhc/mhc_nodefer_dqa1_table4.tsv', sep='\t'); print(dq.columns.tolist()); print(dq.arm.unique() if 'arm' in dq else None)

# %% cell 206: Aggregating MHC per-gene reads by arm
print(nd.unit_type.unique(), nd.arm.unique())
genes = ['HLA-A','HLA-B','HLA-C','HLA-DRB1','HLA-DQA1','HLA-DQB1','HLA-DPB1','HLA-DRB3','HLA-DRB5','C4A','C4B','CYP21A2','MICA']
g1 = nd[(nd.library_set=='primary24')|(~nd.library.str.startswith('Brazil'))]
g1 = g1[~g1.library.str.startswith('Brazil')]
print(sorted(g1.unit[g1.unit_type!='region'].unique())[:30], g1.unit_type.unique())
gb = pd.read_csv('tables/mhc/mhc_gene_by_arm.tsv', sep='\t'); print(gb.columns.tolist()); print(gb.arm.unique(), gb.feature.unique() if 'feature' in gb else '')

# %% cell 208: Building MHC gene and DQA1 figure tables
genes = ['HLA-A','HLA-B','HLA-C','HLA-DRB1','HLA-DQA1','HLA-DQB1','HLA-DPB1','HLA-DRB3','HLA-DRB5']
prim = lambda d: d[~d.library.str.startswith('Brazil')]
a = prim(nd[(nd.unit_type=='gene_cds')&nd.unit.isin(genes)&nd.arm.isin(['grch38','chm13_to_grch38','chm13_to_grch38_nodefer_hd5','chm13'])])
a = a.groupby(['arm','unit']).agg(reads=('reads_conf_dedup','sum'), mm=('mm_other','sum'), ab=('aligned_bases','sum'), nlib=('library','nunique')).reset_index().rename(columns={'unit':'gene'})
b = prim(gb[(gb.feature=='cds')&gb.gene.isin(genes)&(gb.arm=='cn1')]).groupby(['arm','gene']).agg(reads=('reads_conf_dedup','sum'), mm=('mm_other','sum'), ab=('aligned_bases','sum'), nlib=('library','nunique')).reset_index()
mg = pd.concat([a,b]); mg['mm_per_kb']=1000*mg.mm/mg.ab
mg.to_csv('fig_data/mhc_gene_arms.tsv', sep='\t', index=False)
print(mg.pivot(index='gene', columns='arm', values='reads').to_string())
d = dq[(dq['filter']==dq['filter'].unique()[0])]
print(dq['filter'].unique())
d = dq[dq['filter'].str.contains('track_MAPQ25')] if dq['filter'].str.contains('track_MAPQ25').any() else dq
d = d[d.arm.isin(['hs37d5','chm13_to_hs37d5','chm13_to_hs37d5_nodefer_hd5','chm13_to_hs37d5_nodefer_hd15','chm13'])]
d.to_csv('fig_data/mhc_dqa1_table4.tsv', sep='\t', index=False)
# Supplementary Fig. 11 (referee revision): all nine Table 4 sites, confident deduplicated reads, GRCh37 routes and native T2T
_dq11 = pd.concat([pd.read_csv('tables/mhc/mhc_dqa1_table4_by_arm.tsv', sep='\t'), pd.read_csv('tables/mhc/mhc_nodefer_dqa1_table4.tsv', sep='\t')]).drop_duplicates(['arm','rsid','filter'])
d11 = _dq11[_dq11['filter'].str.contains('track_MAPQ25') & _dq11.arm.isin(['hs37d5','chm13_to_hs37d5','cn1_to_hs37d5','chm13_to_hs37d5_nodefer_hd5','chm13_to_hs37d5_nodefer_hd15','chm13','cn1'])]
d11.to_csv('fig_data/mhc_dqa1_nine_sites.tsv', sep='\t', index=False)
print(d.pivot(index='rsid', columns='arm', values='pooled_read_derived_fraction').round(2).to_string()); print(d[['rsid','paper_PRH_derived_freq']].drop_duplicates().to_string())

# %% cell 210: Coding pipeline survey into feature matrix
sv = pd.read_csv('tables/pipe/pipe_survey.tsv', sep='\t')
short = ['nf-core/eager 2.5.3','nf-core/eager 3.0dev','AWS iGenomes','PALEOMIX','EAGER 1','Mapache','GenErode','DNAharvester','sedimix','quicksand','aMeta','nf-core/coproid','Reich lab / AADR','MPI-EVA profiles','Poseidon','levioSAM2 workflow']
sv['short']=short
def yn(s):
    s=str(s).lower()
    if s.startswith('yes'): return 'yes'
    if s.startswith('no') or s.startswith('none'): return 'no'
    if 'not applicable' in s: return 'n/a'
    if 'not documented' in s: return 'not documented'
    return 'partial'
mat = pd.DataFrame({'pipeline':sv.short,'category':sv.category,
  'Accepts custom FASTA':sv.supports_any_fasta.map(yn),
  'Offers CHM13 (key/profile)':sv.chm13_status.map(lambda s: 'partial' if 'igenomes key' in str(s).lower() or 'ships a chm13' in str(s).lower() else ('yes' if 'intended' in str(s).lower() else ('not documented' if 'not documented' in str(s).lower() else 'no'))),
  'Ships and tests CHM13':sv.ships_and_tests_chm13.map(lambda s: 'partial' if 'ships (untested' in str(s).lower() or str(s).lower().startswith('yes for modern') else yn(s)),
  'Lift-over stage':sv.liftover_stage.map(lambda s: 'yes' if 'is the lift-over' in str(s).lower() else yn(s)),
  'Pangenome graph':sv.pangenome_graph_option.map(yn),
  'aDNA damage-aware mapping':['yes']*15+['no']})
mat.to_csv('fig_data/pipeline_matrix.tsv', sep='\t', index=False)
print(mat.drop(columns='category').to_string(index=False))
print(sv[['short','pangenome_graph_option','liftover_stage','default_mapper']].to_string(max_colwidth=60))

# %% cell 212: Finalising pipeline matrix codes
mat = mat.drop(columns='aDNA damage-aware mapping')
mat.loc[mat.pipeline.isin(['AWS iGenomes','quicksand','aMeta']),'Accepts custom FASTA']='n/a'
mat.loc[mat.pipeline.isin(['AWS iGenomes']),['Lift-over stage','Pangenome graph']]='n/a'
mat.to_csv('fig_data/pipeline_matrix.tsv', sep='\t', index=False); print(mat.iloc[:, 2:].apply(lambda c: c.value_counts()).fillna(0).astype(int))

# %% cell 214: Writing Variants summary to file


# %% cell 218: Inspecting gene gain/loss table for difficult genes
gg = pd.read_csv('tables/cov/cov_gene_gain_loss.tsv.gz', sep='\t'); print(gg.shape); print(gg.columns.tolist()); print(gg.comparison.unique() if 'comparison' in gg else gg.iloc[:2].T)
tg = pd.read_csv('tables/cov/cov_top_gains_losses.tsv', sep='\t'); print(tg.columns.tolist()); print(tg.head(3).T)

# %% cell 220: Building difficult-gene change table (CMRG benchmark and MHC genes)
cmrg = set(pd.read_csv('regions/pack/hs37d5/cmrg_genes.bed', sep='\t', header=None)[3]) | set(pd.read_csv('regions/pack/grch38/cmrg_genes.bed', sep='\t', header=None)[3])
print(len(cmrg))
same = gg[gg.coordinate_mode=='same_coordinates'].copy()
same['comparison'] = same.test_arm + ' vs ' + same.ref_arm
same['CMRG'] = same.gene.isin(cmrg)
same['HLA_MHC'] = same.gene.str.startswith(('HLA-','MIC','C4A','C4B','CYP21A','TNX'))
h = same[(same.CMRG|same.HLA_MHC)]
sig = h[(h.pooled24_diff_pct_ge1x.abs()>=1)&((h.n_lib_gain_pct_ge1x>=3)|(h.n_lib_loss_pct_ge1x>=3))]
print(sig.groupby(['comparison']).apply(lambda d: pd.Series({'gain':(d.pooled24_diff_pct_ge1x>0).sum(),'loss':(d.pooled24_diff_pct_ge1x<0).sum()})))
keep = ['comparison','gene','CMRG','HLA_MHC','cds_bp_ref','pooled24_pct_ge1x_ref','pooled24_pct_ge1x_test','pooled24_diff_pct_ge1x','pooled24_mean_depth_x_ref','pooled24_mean_depth_x_test','n_lib_gain_pct_ge1x','n_lib_loss_pct_ge1x','wilcoxon_p_pct_ge1x','bh_q_pct_ge1x']
sig = sig[keep].sort_values(['comparison','pooled24_diff_pct_ge1x'], ascending=[True,False])
sig.to_csv('tables/difficult_gene_breadth_changes.tsv', sep='\t', index=False)
print(sig[sig.comparison.str.startswith('chm13_to_hs37d5')|sig.comparison.str.startswith('cn1_to_hs37d5 vs hs37d5')].to_string(index=False, max_colwidth=30))

# %% cell 222: Listing GRCh38 difficult-gene breadth changes
print(sig[sig.comparison.isin(['chm13_to_grch38 vs grch38','cn1_to_grch38 vs grch38'])][['comparison','gene','CMRG','pooled24_pct_ge1x_ref','pooled24_diff_pct_ge1x','n_lib_gain_pct_ge1x','n_lib_loss_pct_ge1x','bh_q_pct_ge1x']].to_string(index=False))

# %% cell 224: Auditing headline numbers against source tables
aud = []
def A(claim, val, src): aud.append((claim, val, src))
pp = pd.read_csv('fig_data/divergence_paired.tsv', sep='\t'); p = pp[(pp.set=='primary_raw')&(pp.metric=='other_mm')]
for (ref,base), g in p.groupby(['reference','baseline']): A(f'non-damage mismatch per read, {ref} vs {base}: median % (n libs, n CI<0)', f"{g.rel_change_pct.median():.2f} ({len(g)}, {(g.ci95_high<0).sum()})", 'results/full/pooled_paired.tsv')
q = pd.read_csv('fig_data/cov_lift_strata_breadth.tsv', sep='\t')
for _, r in q[q.region.isin(['primary_chr1-22_X_Y','cds'])].iterrows(): A(f'breadth >=1x {r.region} {r.arm_label}', f"{r.median_rel_diff_pct:+.3f}% [{r.rel_ci95_low:+.3f},{r.rel_ci95_high:+.3f}] {r.n_gain}/24", 'cov_paired_stats.tsv')
pw = pd.read_csv('tables/var/var_arm_pairwise.tsv', sep='\t'); print(pw.columns.tolist()); print(pw.head(6).to_string())
ma = pd.read_csv('tables/mhc/mhc_paired_stats.tsv', sep='\t')
x = ma[(ma.unit=='MHC')&(ma.metric=='reads_conf_dedup')&(ma.library_set=='primary24')]
for _, r in x.iterrows(): A(f'MHC conf dedup reads {r.arm} vs {r.baseline}', f"{r.median_rel_diff_pct:+.3f}% [{r.boot95_low_pct:+.3f},{r.boot95_high_pct:+.3f}] {r.n_improved}/{r.n_worse}/{r.n_tied}", 'mhc_paired_stats.tsv')
pd.DataFrame(aud, columns=['claim','recomputed_value','source']).to_csv('tables/audit_headline_numbers.tsv', sep='\t', index=False)
print(pd.DataFrame(aud).to_string(index=False))

# %% cell 230: Classifying findings into main versus supplementary
S = [
("F1","T2T-CN1 is the least divergent linear reference for these ancient Indigenous American genomes","Non-damage mismatches per read vs GRCh37 on deduplicated reads confident in all four references (block-bootstrap CI): CN1 -3.35% (24/24 CI<0), CHM13 -1.78% (23/24), GRCh38 -0.33% (24/24); CN1 vs CHM13 -1.45% (lower 24/24, CI<0 23/24)","strong","Main (Fig. 1b)","review_divergence_per_library.tsv"),
("F2","T2T-first mapping with aDNA levioSAM2 lift changes breadth and depth by <0.3% genome-wide","Breadth >=1x vs direct: CN1->GRCh37 +0.276%, CHM13->GRCh37 +0.069%, CN1->GRCh38 +0.225%, CHM13->GRCh38 -0.006% (null)","strong (small effect)","Main (Fig. 2a)","cov_paired_stats.tsv"),
("F3","CN1-lift gains in yield and difficult-sequence breadth come from reads only CN1 places confidently, and are partly misplacement","Of reads confident only after the CN1 lift, 63-68% have MAPQ<25 on GRCh37, GRCh38 and CHM13; a symmetric filter leaves +134k of +2.82M (GRCh37) and -163 of +2.51M (GRCh38); simulation: CN1-lift segdups +1,539 correct / +2,351 incorrect","strong","Main (Fig. 2a,b,c)","review_lift_symmetric_per_library.tsv; sim_mapping_paired.tsv"),
("F4","Lifting trades false-negative for false-positive variant calls and misplaces many of the reads it gains in difficult regions","S1 chr1-22,X: +0.073 pp (CHM13), +0.108 pp (CN1) correct; gained reads misplaced 4.2%/5.1% outside difficult regions, 45% inside, CN1 segdups +1,539 correct / +2,351 incorrect; S2 QUAL>=30 allele level, GRCh37: fewer FN and more FP in all 24 lifted rows (FP +3.0% to +85.7%); FP+FN 0.00% (CHM13) and +0.28% (CN1) at 46.6x","moderate","Main (Fig. 2b; Fig. 3a)","sim_mapping_by_stratum.tsv; sim_depth_series.tsv"),
("F5","GRC small-variant calls are 97% shared with 99.9% genotype concordance; CN1 lift adds low-known-rate segdup calls","CHM13-lift: shared 63,840/65,826, known 95.22% vs 95.45% (n.s.); CN1-lift: +4,432 added, known 91.54% (-3.86 pp, 23/24)","strong","Main (Fig. 3b)","var_arm_pairwise.tsv"),
("F6","Apparent heterozygous calls at CFH and KRT14 are CHM13-created paralogue artefacts","No filter-passing call on direct GRCh37; 99% of the CHM13 variant reads align to CFHR1 or KRT16P6 on GRCh37","strong","Main (text)","var_chm13_vs_hs37d5_classes.tsv"),
("F7","MHC: native CHM13 gains reads, the standard lift does not transfer them, and CN1 has more MHC mismatches than CHM13","CHM13 vs GRCh38 +0.83% reads, -6.6% mismatch; lift +0.29%; CN1 vs CHM13 -0.72% reads, +15.7% mismatch","strong","Main (Fig. 4)","mhc_paired_stats.tsv"),
("F8","HLA-DQA1 allele read fractions are reference-dependent (technical caution; supplement)","rs3207966/rs1047985 derived fraction 0.60/0.61 (GRCh37, 25 and 44 confident reads) vs 0.99/0.98 (CHM13); GRCh37 direct, both lifts and native CN1 identical at all nine sites","strong","Supp (Supplementary Fig. 11)","mhc_dqa1_table4_by_arm.tsv"),
("F9","No aDNA pipeline ships and tests CHM13 or has a lift-over stage","0/13 pipelines/conventions (nf-core/eager 2.x and 3.x counted once); eager 3.0dev CHM13 iGenomes key = unmasked chrY PAR, non-rCRS chrM","strong (documentation-based)","Supp (Supplementary Fig. 12)","pipe_survey.tsv"),
("S1","No-defer lift transfers the MHC gain at a mismatch cost","+0.87% reads vs GRCh38; gained reads 1.9% mismatch vs 0.21%; 1,040 conflicting placements","moderate","Supp","mhc_nodefer_*.tsv"),
("S2","Sex-chromosome losses after lifting","chrX PAR -35.3% (CHM13->GRCh38), -8.6% (CN1->GRCh37); chrY -1.6 to -5.7%","strong (negative)","Supp","cov_paired_stats.tsv"),
("S3","Divergence result does not depend on duplicates or read sampling","CN1 vs CHM13 lower in 24/24 libraries without duplicate removal, after 5' or fragment-level removal and in random 300k samples; no block-bootstrap CI above zero","strong","Supp","review_divergence_per_library.tsv"),
("S4","Literal project QC depth rule suppresses recall in deep data","recall 0.17 at 46.6x; lifted vs direct +0.02%/-0.04% (null)","strong (methodological negative)","Supp","sim_variant_accuracy.tsv"),
("S5","Lifting loses decoy/GL reads by design","S1 all contigs -0.35 pp (CHM13), -0.30 pp (CN1); decoy reads -34.5 pp","strong","Supp","sim_mapping_paired.tsv"),
("S6","Cost of the T2T-first route","lift 8-9% of T2T mapping CPU; whole route 2.2-2.3x direct mapping CPU","moderate (simulated reads)","Supp","sim_runtime.tsv"),
("S7","Seed length 32 drops the most damaged reads of untreated data","exome or exported pilot subsets: yield -0.41 to +0.37%; untreated Enoque65: -0.46 to -0.53%, lost reads 6.7x the damage-type mismatches; equal on every reference","strong (negative)","Supp","seed_l32_vs_l1024.tsv; review_seed_Enoque65.tsv"),
("S8","Authentication and QC","Lindo exomes (no uracil removal described) 0.4-5.4% 5' C>T; Enoque65 27%; duplication 33-98%; contamination mostly 0-3%","strong","Supp","adna_qc_summary.tsv"),
("S9","Literature validation; HLA-DQA1 pooled read fractions depend on the reference","sex 11/13, mt haplogroups 16/16 consistent, depth rho 0.95; read length not correlated; Table 4 UTR5 sites: pooled read fractions differ between GRCh37 and CHM13, published fixation neither confirmed nor refuted","strong","Supp","lit_validation/*"),
("S10","Brazil export sensitivity arm","GRCh37-ordered exports; provisional; +1.1% breadth Brazil12 in all arms","weak (provisional input)","Supp","cov_paired_stats.tsv"),
("S11","Sequence absent from GRCh37 is mostly satellite","60% satellite; 607 CHM13 high-tier sites","strong","Supp","newregions; var_chm13_vs_hs37d5_classes.tsv"),
]
st = pd.DataFrame(S, columns=['id','finding','key_numbers','strength','placement','source_tables']); st.to_csv('tables/findings_by_strength.tsv', sep='\t', index=False); print(st[['id','strength','placement']].to_string(index=False))

# %% cell 232: Preparing workbook sheet tables
os.makedirs('wb', exist_ok=True)
E='tables/existing/'
def rd(p, **k): return pd.read_csv(p, sep='\t', **k)
sheets = []
def add(name, df, desc, src):
    assert len(name) <= 31, name
    df.to_csv(f'wb/{name}.tsv', sep='\t', index=False); sheets.append((name, desc, src, df.shape[0], df.shape[1]))
add('T01_libraries_QC', rd(E+'adna_qc__adna_qc_summary.tsv').replace({'qc_flags': {r'3p-only_damage\(orientation\)': '3p-only_damage(cause_not_established)'}}, regex=True), 'Per-library authentication and QC (CN1 BAMs): damage, fragment length, mapDamage, duplication, sex, chrX and mtDNA contamination, flags. Technical metrics only.', 'results/adna_qc/adna_qc_summary.tsv')
add('T02_yield_by_arm', rd(E+'full__pooled_yield.tsv'), 'MAPQ>=25 nuclear read yield per library and arm (4 direct + 4 lifted).', 'results/full/pooled_yield.tsv')
add('T03_divergence_paired', rd('analysis/review_checks/tables/review_divergence_per_library.tsv'), 'Per-library non-damage mismatch and indel rate per read on reads confidently placed by all four references, relative to a baseline reference: all shared reads, after duplicate removal (5-prime position on hs37d5, CN1 or CHM13; fragment level) and in random 300,000-read samples; normal-approximation and 1-Mb block-bootstrap 95% CIs. The manuscript uses read set dedup_5p_hs37d5 with the block-bootstrap CI.', 'analysis/review_checks/code/join_div.py')
add('T04_cohort_summary', (lambda d: d[~d.metric.str.match(r'(othermm|indels)_') & ~d.metric.isin(['CtoT_5p_pos1','GtoA_3p_pos1'])])(rd(E+'full__summary_cohort.tsv')), 'Cohort medians of yield and new-sequence fractions (24 primary libraries); divergence is in Supplementary Table 3; terminal damage is in Supplementary Table 1 (T01) only.', 'results/full/summary_cohort.tsv')
cg = rd('tables/cov/cov_genome.tsv'); add('T05_cov_genome', cg, 'Breadth (bp >=1/3/10x) and depth per library x arm x genome scope; MAPQ>=25, primary, duplicates removed (samtools markdup -r).', 'cov_genome.tsv')
cps = rd('tables/cov/cov_paired_stats.tsv'); cps5 = cps[(cps.library_group.isin(['primary24','exome23','shotgun_Enoque65']))&(cps.metric.isin(['bp_ge1x','bp_ge3x','bp_ge10x','aligned_bases_bp','mean_depth_x','reads']))&(cps.region_set!='gene_matched_cds')]
add('T06_cov_paired_strata', cps5, 'Paired comparisons of breadth/depth per region (genome, CDS, GIAB v3.6 strata, CDS x strata, CMRG benchmark genes): median relative difference, bootstrap 95% CI, Wilcoxon p, BH q, libraries with gain/loss.', 'cov_paired_stats.tsv (subset)')
add('T07_cov_difficult_genes', rd('tables/difficult_gene_breadth_changes.tsv'), 'CMRG benchmark genes and MHC genes whose pooled-24 CDS breadth >=1x changes by >=1 percentage point with >=3 libraries changing in the same direction.', 'cov_gene_gain_loss.tsv.gz')
add('T08_cov_top_gains_losses', rd('tables/cov/cov_top_gains_losses.tsv'), 'Top-20 gene, CMRG gene and stratum gains and losses per comparison family. The KRT14 gain on CHM13 and after the CHM13 lift is the paralogue artefact of Supplementary Note 6 (GRCh37 17:39739599; reads of the pseudogene KRT16P6), not a gain in coverage of the gene.', 'cov_top_gains_losses.tsv')
sp = rd('tables/sim/sim_mapping_paired.tsv'); add('T09_sim_mapping_paired', sp[sp.simulator=='gargammel'], 'Simulation S1 (gargammel): lifted vs direct mapping on the same reads; delta sensitivity with 95% CI, McNemar p, error rates, by damage level, read set, build, stratum and MAPQ threshold. damage_level "user" = exome-like.', 'sim_mapping_paired.tsv (gargammel rows)')
add('T10_sim_strata_correct', rd('fig_data/sim_stratum_correct_incorrect.tsv'), 'Simulation S1: correct and incorrect MAPQ>=25 placements per stratum for direct and lifted arms, and their differences. damage_level "user" = exome-like.', 'derived from sim_mapping_by_stratum.tsv')
sv = rd('tables/sim/sim_variant_accuracy.tsv'); add('T11_sim_variant_accuracy', sv, 'Simulation S2: ancientised HG002 exome reads vs GIAB v4.2.1 and CMRG truth; precision, recall, F1, FP, FN, relative change in errors vs direct with 95% CI. damage_level "user" = exome-like; ancientiser: gargammel = exome-like, all read pairs (primary); gargammel_25pct_pairs = no-damage and untreated levels, a random 25% of pairs; gargammel_first_half_of_pairs = exome-like replicate on half of the pairs; project_ancientiser_25pct_pairs = cross-check with the second simulator.', 'sim_variant_accuracy.tsv')
ds = rd('tables/sim/sim_depth_series.tsv'); add('T12_sim_depth_series', ds[(ds.stratum=='all')], 'Simulation S2 depth series (46.6x to 2x) for all damage levels, call sets and truth sets. damage_level "user" = exome-like.', 'sim_depth_series.tsv (stratum = all)')
add('T13_sim_runtime', rd('tables/sim/sim_runtime.tsv'), 'Simulation S3: wall, CPU and peak memory of direct mapping and lift steps (2 M reads, 16 threads).', 'sim_runtime.tsv')
add('T14_var_arm_summary', rd('tables/var/var_arm_site_summary_by_contig_scope.tsv'), 'High-tier small-variant sites per arm, split into chr1-22,X,Y and other contigs, with % known in 1000 Genomes.', 'var_arm_site_summary_by_contig_scope.tsv')
add('T15_var_arm_pairwise', rd('tables/var/var_arm_pairwise.tsv'), 'Site sharing and genotype concordance between direct, CHM13-lifted and CN1-lifted call sets.', 'var_arm_pairwise.tsv')
add('T16_var_lift_paired', rd('tables/var/var_library_paired_stats_primary_chromosomes.tsv'), 'Per-library paired lifted-minus-direct statistics on chr1-22,X,Y (Hodges-Lehmann 95% CI, Wilcoxon p).', 'var_library_paired_stats_primary_chromosomes.tsv')
add('T17_var_private_sites', rd('tables/var/var_private_sites_by_contig_class.tsv'), 'Sites removed or added by lifting, by contig class, with quality proxies.', 'var_private_sites_by_contig_class.tsv')
add('T18_chm13_vs_hs37d5', rd('tables/var/var_chm13_vs_hs37d5_classes.tsv'), 'CHM13-native vs hs37d5-direct high-tier sites by cause (reference-allele flip, paralogue/segdup, sequence absent, not liftable). The n_impact_* and n_consequence_* rows are tallies of Ensembl VEP 116 coding classes per cause, given to describe the classes and not interpreted; rows with direction = lift are CrossMap 0.7.3 counts for the same sites.', 'var_chm13_vs_hs37d5_classes.tsv')
mp = rd('tables/mhc/mhc_paired_stats.tsv'); add('T21_mhc_paired', mp[(mp.unit_type if 'unit_type' in mp else mp.unit).notna() & (~mp.requested_gene | mp.requested_gene)].query("library_set=='primary24'"), 'MHC: paired comparisons per region and requested gene (reads, breadth, depth, non-damage mismatch rate), 24 primary libraries.', 'mhc_paired_stats.tsv (primary24)')
add('T22_mhc_gene_arms', rd('fig_data/mhc_gene_arms.tsv'), 'Pooled (24 libraries) confident deduplicated CDS reads and non-damage mismatches per HLA gene for direct GRCh38, standard CHM13 lift, no-defer lift, native CHM13 and native CN1.', 'mhc_nodefer_region_gene.tsv; mhc_gene_by_arm.tsv')
add('T23_mhc_nodefer_paired', rd('tables/mhc/mhc_nodefer_paired_stats.tsv'), 'MHC follow-up: lift without the defer-target BED (hdist 5 and 15) vs direct and standard lift.', 'mhc_nodefer_paired_stats.tsv')
add('T24_hla_dqa1_table4', pd.concat([rd('tables/mhc/mhc_dqa1_table4_by_arm.tsv'), rd('tables/mhc/mhc_nodefer_dqa1_table4.tsv')]).drop_duplicates(['arm', 'rsid', 'filter']), 'Lindo 2016 Table 4 HLA-DQA1 SNPs: pooled ancestral/derived read counts by arm (23 Lindo libraries, aggregate).', 'mhc_dqa1_table4_by_arm.tsv; mhc_nodefer_dqa1_table4.tsv')
add('T25_newseq_per_library', rd(E+'full__pooled_newseq.tsv'), 'Confident reads in sequence absent from GRCh37/GRCh38/the other T2T assembly, per library.', 'results/full/pooled_newseq.tsv')
nc = pd.concat([rd(E+'newregions__chm13_class_summary.tsv').assign(reference='CHM13'), rd(E+'newregions__cn1_class_summary.tsv').assign(reference='CN1')])
add('T26_newseq_classes', nc, 'Loci in T2T-only sequence by sequence class and GRC fate, with damage and length (authenticity).', 'results/newregions/*_class_summary.tsv')
add('T27_cn1_specific_loci', rd(E+'newregions__cn1_specific_loci.tsv'), 'CN1 sequence absent from CHM13 with read support (332 loci).', 'results/newregions/cn1_specific_loci.tsv')
add('T28_gained_gene_loci', pd.concat([rd(E+'newregions__chm13_gained_gene_loci.tsv').assign(reference='CHM13'), rd(E+'newregions__cn1_gained_gene_loci.tsv').assign(reference='CN1')]), 'Gene loci genuinely gained by T2T mapping (>=20 reads in >=3 libraries).', 'results/newregions/*_gained_gene_loci.tsv')
add('T29_pipeline_survey', rd('tables/pipe/pipe_survey.tsv'), 'aDNA pipelines and conventions: references shipped/documented, CHM13 status, lift-over and graph options, CHM13 breakpoints, sources (checked 1-2 December 2026).', 'pipe_survey.tsv')
add('T30_t2t_adna_literature', rd('tables/pipe/pipe_t2t_adna_literature.tsv'), 'Publications using T2T or pangenome references with ancient or archaic DNA.', 'pipe_t2t_adna_literature.tsv')
add('T32_findings_by_strength', rd('tables/findings_by_strength.tsv'), 'Findings of the primary analyses (Supplementary Tables 1-40) classified by strength of evidence and placement (main figure vs supplement); the control analyses are in Supplementary Tables 41-62.', 'this study')
add('T33_lit_validation', rd(E+'lit_validation__lindo2016_per_library_comparison.tsv'), 'Validation of hs37d5 results against Lindo 2016 Supplementary Tables 1-3 (technical metrics).', 'results/lit_validation/')
add('T34_seed_validation', rd(E+'seed_validation__seed_l32_vs_l1024.tsv'), 'bwa aln seed length -l 32 vs -l 1024: MAPQ>=25 yield per reference.', 'results/seed_validation/')
add('T35_audit', rd('tables/audit_headline_numbers.tsv'), 'Headline numbers recomputed from the source tables for the manuscript.', 'this study')
idx = pd.DataFrame(sheets, columns=['sheet','description','source','rows','columns']); idx.to_csv('wb/_index.tsv', sep='\t', index=False)
print(idx[['sheet','rows','columns']].to_string(index=False))

# %% cell 234: Removing per-individual haplogroups from workbook
t = rd('wb/T33_lit_validation.tsv'); print(t.columns.tolist())
t = t.drop(columns=[c for c in t.columns if c in ('paper_mt','our_mt','mt_quality')])
t.to_csv('wb/T33_lit_validation.tsv', sep='\t', index=False); print(t.columns.tolist())

# %% cell 248: Preparing variant figure data
pv = rd('tables/var/var_private_sites_by_contig_class.tsv'); print(pv.to_string())

# %% cell 250: Writing variant figure data
pv.to_csv('fig_data/var_private_sites.tsv', sep='\t', index=False)
# known-rate per library paired (for strip)
lm = rd('tables/var/var_library_arm_metrics.tsv'); print(lm.columns.tolist()[:30]); print(lm.arm.unique())

# %% cell 278: Collecting column layouts for supplementary figures
def cols(p, n=2, **k):
    d = rd(p, **k); print('\n##', p, d.shape); print(d.head(n).T.to_string(max_colwidth=40)[:1800]); return d
qc = cols('wb/T01_libraries_QC.tsv', 1)
yl = cols('wb/T02_yield_by_arm.tsv', 1); print(yl.arm.unique())
sd = cols('wb/T34_seed_validation.tsv', 2)
dm = cols('tables/existing/full__pooled_damage.tsv', 2)
ma = cols('tables/sim/sim_mapping_accuracy.tsv', 1); print(ma.arm.unique(), ma.read_length_bin_bp.unique() if 'read_length_bin_bp' in ma else '', ma.contig_scope.unique() if 'contig_scope' in ma else '')
rt = cols('tables/sim/sim_runtime.tsv', 24)

# %% cell 280: Preparing supplementary figure data tables
import numpy as np
# S-sim mapping: sensitivity/error by mapq & damage (gw, hs37d5, all stratum, all length), and by read length at MAPQ25
ma = rd('tables/sim/sim_mapping_accuracy.tsv')
m1 = ma[(ma.simulator=='gargammel')&(ma.read_set=='gw')&(ma.coord=='hs37d5')&(ma.stratum.isin(['all','contig_primary_1_22_X']))&(~ma.arm.str.contains('Slifted'))]
m1.to_csv('fig_data/sim_s1_accuracy.tsv', sep='\t', index=False); print(m1.groupby(['damage_level','length_profile','stratum']).size())
# S2 callsets
sv = rd('tables/sim/sim_variant_accuracy.tsv'); print(sv.groupby(['ancientiser','damage_level','coord','callset','truthset','match_level','vtype','depth_label','stratum']).size().shape)
sv.to_csv('fig_data/sim_s2_accuracy.tsv', sep='\t', index=False)
vs = rd('tables/sim/sim_variant_by_stratum.tsv'); print(vs.stratum.unique()); 
v2 = vs[(vs.ancientiser=='gargammel')&(vs.damage_level=='user')&(vs.depth_label=='full')&(vs.callset=='projectqc_nodepth')&(vs.match_level=='allele')&(vs.vtype=='SNV+INDEL')&(vs.truthset=='v4.2.1_x_cds50')&(~vs.arm.str.startswith('direct'))]
v2.to_csv('fig_data/sim_s2_strata.tsv', sep='\t', index=False); print(v2[['coord','arm','stratum','n_truth','rel_change_errors_vs_direct_pct','rel_change_ci95_lo_pct','rel_change_ci95_hi_pct']].to_string(index=False))
rt = rd('tables/sim/sim_runtime.tsv'); rt.to_csv('fig_data/sim_runtime.tsv', sep='\t', index=False); print(rt[['step','cpu_s','wall_s','max_rss_gib','kind']].to_string(index=False))

# %% cell 282: Preparing variant, MHC and new-sequence supplementary data
cl = rd('tables/var/var_chm13_vs_hs37d5_classes.tsv'); print(cl.columns.tolist()); print(cl.direction.unique(), cl['class'].unique(), cl.metric.unique()[:25], cl.library_set.unique(), cl.subclass.unique()[:8])
c2 = cl[(cl.library_set=='primary24')&(cl.subclass=='ALL')&cl.metric.isin(['n_sites','pct_known_1kg','pct_known'])]
print(c2.to_string(index=False))
c2.to_csv('fig_data/var_chm13_vs_hs37d5_classes.tsv', sep='\t', index=False)
ra = rd('tables/mhc/mhc_region_by_arm.tsv'); r2 = ra[(ra.region.isin(['MHC','MHC_CDS']))&(~ra.library.str.startswith('Brazil'))][['library','arm','region','reads_conf_dedup','bases_ge1x','mean_depth']]; r2.to_csv('fig_data/mhc_region_by_arm.tsv', sep='\t', index=False)
mm = rd('tables/mhc/mhc_mismatch_by_arm.tsv'); print(mm.columns.tolist()); print(mm.read_set.unique() if 'read_set' in mm else '', mm.region.unique()[:8])

# %% cell 284 (data preparation part): Preparing coverage and MHC supplementary figure data
mm = rd('tables/mhc/mhc_mismatch_by_arm.tsv'); print(mm.readset.unique())
m2 = mm[(mm.region=='MHC')&(~mm.library.str.startswith('Brazil'))]; m2.to_csv('fig_data/mhc_mismatch_by_arm.tsv', sep='\t', index=False)
cps = rd('tables/cov/cov_paired_stats.tsv')
d = cps[(cps.library_group=='primary24')&(cps.metric.isin(['bp_ge1x','bp_ge3x','bp_ge10x','aligned_bases_bp']))&(cps.coordinate_mode=='same_coordinates')&cps.region.isin(['cds','primary_chr1-22_X_Y','false_dup_correct_copy','false_dup_incorrect_copy','collapsed_dup_FP','CMRG_falselyduplicatedgenes','chrX_PAR','chrY','chrX'])&cps.ref_arm.isin(['hs37d5','grch38'])]
d.to_csv('fig_data/cov_supp.tsv', sep='\t', index=False)
x = cps[(cps.library_group=='primary24')&(cps.metric.isin(['bp_ge1x','aligned_bases_bp']))&(cps.coordinate_mode=='cross_build_same_region_name')&(cps.region=='primary_chr1-22_X_Y')]; x.to_csv('fig_data/cov_direct_builds.tsv', sep='\t', index=False)
b = cps[(cps.library_group.isin(['sensitivity_Brazil2','sensitivity_Brazil12','shotgun_Enoque65','exome23']))&(cps.metric=='bp_ge1x')&(cps.coordinate_mode=='same_coordinates')&cps.region.isin(['primary_chr1-22_X_Y','cds','lowmappability','segdups'])&cps.ref_arm.isin(['hs37d5','grch38'])]; b.to_csv('fig_data/cov_groups.tsv', sep='\t', index=False)


# %% cell 299: Inspecting table layouts for manuscript numbers
pd.set_option('display.width', 250)
a = rd('tables/var/var_arm_site_summary_by_contig_scope.tsv'); print(a.to_string(max_colwidth=30))
b = rd('tables/var/var_library_paired_stats_primary_chromosomes.tsv'); print(b.T.to_string(max_colwidth=28))
pw = rd('tables/var/var_arm_pairwise.tsv'); print(pw[(pw.library_set=='primary24')&(pw.tier=='high')&(pw.build=='hs37d5')].to_string(max_colwidth=40))
cs = rd('tables/cov/cov_strata.tsv'); print(cs.library.unique()[-4:], cs.analysis_set.unique(), cs.library_group.unique())
nds = rd('tables/mhc/mhc_nodefer_paired_stats.tsv'); print(nds.columns.tolist()); print(nds.arm.unique(), nds.baseline.unique(), nds.metric.unique()[:12], nds.unit.unique()[:12])

# %% cell 307: Computing manuscript numbers, part 1
import json, numpy as np, pandas as pd
from scipy import stats
rd = lambda p, **k: pd.read_csv(p, sep='\t', **k)
N = {}
def pct(x, d=2, sign=True): return (f"{x:+.{d}f}" if sign else f"{x:.{d}f}").replace('-', '−')
def ci(lo, hi, d=2): return f"{pct(lo,d)} to {pct(hi,d)}"
qc = rd('wb/T01_libraries_QC.tsv'); prim = qc[~qc['sample'].str.startswith('Brazil')]; ex = prim[prim['sample']!='Enoque65']
N['n_primary']=len(prim); N['n_exome']=len(ex)
N['ex_ct5_min']=f"{100*ex.CtoT_5p_pos1.min():.1f}"; N['ex_ct5_max']=f"{100*ex.CtoT_5p_pos1.max():.1f}"
e=prim[prim['sample']=='Enoque65'].iloc[0]; N['enq_ct5']=f"{100*e.CtoT_5p_pos1:.1f}"; N['enq_ga3']=f"{100*e.GtoA_3p_pos1:.1f}"; N['enq_len']=int(e.median_fragment_len)
N['dup_min']=f"{100*ex.dup_rate.min():.0f}"; N['dup_max']=f"{100*ex.dup_rate.max():.0f}"; N['dup_med']=f"{100*ex.dup_rate.median():.0f}"
N['n_lowcomplex']=int((prim.dedup_mapq25_reads<1e6).sum())
sc = rd('tables/existing/full__summary_cohort.tsv').set_index('metric')
sps = rd('tables/existing/full__summary_per_sample.tsv'); N['reads_total_B']=f"{sps[sps.set=='primary_raw'].reads.sum()/1e9:.2f}"
for a in ['hs37d5','grch38','chm13','cn1','chm13_to_hs37d5','cn1_to_hs37d5','chm13_to_grch38','cn1_to_grch38']: N[f'yield_{a}']=f"{sc.loc['pct_mapq25_'+a,'median']:.2f}"
pp = rd('fig_data/divergence_paired.tsv'); p = pp[pp.set=='primary_raw']
for (ref,base,met), g in p.groupby(['reference','baseline','metric']):
    k=f"div_{met}_{ref}_vs_{base}"; N[k]=pct(g.rel_change_pct.median()); N[k+'_n']=int((g.ci95_high<0).sum()); N[k+'_min']=pct(g.rel_change_pct.min()); N[k+'_max']=pct(g.rel_change_pct.max())
w = p[(p.metric=='other_mm')&(p.baseline=='hs37d5')].pivot(index='sample', columns='reference', values='rel_change_pct')
fr = stats.friedmanchisquare(w.grch38, w.chm13, w.cn1); N['friedman_chi2']=f"{fr.statistic:.1f}"; N['friedman_p']=f"{fr.pvalue:.1e}"; N['kendall_w']=f"{fr.statistic/(24*2):.2f}"
cc = p[(p.metric=='other_mm')&(p.baseline=='chm13')&(p.reference=='cn1')].rel_change_pct
N['cn1_vs_chm13_wilcoxon_p']=f"{stats.wilcoxon(cc).pvalue:.1e}"; N['cn1_vs_chm13_nlower']=int((cc<0).sum())
cps = rd('tables/cov/cov_paired_stats.tsv'); c = cps[(cps.library_group=='primary24')&(cps.coordinate_mode=='same_coordinates')]
def cov(test, ref, region, metric='bp_ge1x', d=None):
    r = c[(c.test_arm==test)&(c.ref_arm==ref)&(c.region==region)&(c.metric==metric)].iloc[0]
    if d is None: d = 1 if abs(r.median_rel_diff_pct)>=1 else (2 if abs(r.median_rel_diff_pct)>=0.1 else 3)
    return dict(v=pct(r.median_rel_diff_pct, d), ci=ci(r.rel_ci95_low, r.rel_ci95_high, d), g=int(r.n_gain), l=int(r.n_loss), p=f"{r.wilcoxon_p:.1e}", q=f"{r.wilcoxon_p_bh:.1e}")
for t, rf_ in [('chm13_to_hs37d5','hs37d5'),('cn1_to_hs37d5','hs37d5'),('chm13_to_grch38','grch38'),('cn1_to_grch38','grch38')]:
    regs = ['primary_chr1-22_X_Y','cds','notdifficult','lowmappability','segdups','cds_x_lowmappability','cds_x_segdups','MHC','chrX_PAR','chrY','cmrg_gene_spans','KIR'] + (['false_dup_correct_copy','collapsed_dup_FP'] if rf_=='grch38' else [])
    for reg in regs:
        d = 3 if reg in ('primary_chr1-22_X_Y','cds','notdifficult') else None
        for kk, vv in cov(t, rf_, reg, d=d).items(): N[f"cov_{t}_{reg.replace('-','_')}_{kk}"]=vv
    x = cov(t, rf_, 'cds', 'aligned_bases_bp', 3); N[f'depth_{t}_cds_v']=x['v']; N[f'depth_{t}_cds_g']=x['g']
x = cov('cn1_to_hs37d5','chm13_to_hs37d5','primary_chr1-22_X_Y', d=3); N['cov_cn1lift_vs_chm13lift_v']=x['v']; N['cov_cn1lift_vs_chm13lift_g']=x['g']
cb = cps[(cps.library_group=='primary24')&(cps.coordinate_mode=='cross_build_same_region_name')&(cps.region=='primary_chr1-22_X_Y')&(cps.metric=='bp_ge1x')]
for r in cb.itertuples(): N[f'covabs_{r.test_arm}_vs_{r.ref_arm}']=pct(r.median_rel_diff_pct,3); N[f'covabs_{r.test_arm}_vs_{r.ref_arm}_g']=int(r.n_gain)
cs = rd('tables/cov/cov_strata.tsv'); po = cs[(cs.library=='POOLED_primary24')&(cs.region=='cds')].set_index('arm')
for a in ['hs37d5','chm13_to_hs37d5','cn1_to_hs37d5','grch38','chm13_to_grch38','cn1_to_grch38']: N[f'pooled_cds1x_{a}']=f"{po.loc[a,'pct_ge1x']:.2f}"; N[f'pooled_cds10x_{a}']=f"{po.loc[a,'pct_ge10x']:.2f}"
cg = rd('tables/cov/cov_genome.tsv'); print(cg.columns.tolist()); print(cg.scope.unique() if 'scope' in cg else '')
json.dump(N, open('numbers/N_part1.json','w'), ensure_ascii=False); print(len(N))

# %% cell 309: Computing manuscript numbers, part 2
g = cg[(cg.analysis_set=='primary')&(cg.scope=='genome_all_contigs')&(cg.arm=='hs37d5')]
N['reads_q25_before_M']=f"{g.reads_mapq25_before_dedup.sum()/1e6:,.0f}"; N['reads_q25_dedup_M']=f"{g.reads_dedup.sum()/1e6:,.0f}"
dd = cg[(cg.analysis_set=='primary')&(cg.scope=='primary_chr1-22_X_Y')&(cg.arm=='hs37d5')]
cd = cs[(cs.analysis_set=='primary')&(cs.region=='cds')&(cs.arm=='hs37d5')]
exo = cd[cd.library!='Enoque65']; N['exome_cds_depth_med']=f"{exo.mean_depth_x.median():.1f}"; N['exome_cds_depth_min']=f"{exo.mean_depth_x.min():.1f}"; N['exome_cds_depth_max']=f"{exo.mean_depth_x.max():.1f}"
N['enq_genome_depth']=f"{dd[dd.library=='Enoque65'].mean_depth_x.iloc[0]:.2f}"
# --- simulation S1
sp = rd('tables/sim/sim_mapping_paired.tsv'); s = sp[(sp.simulator=='gargammel')&(sp.read_set=='gw')&(sp.mapq_min==25)&(~sp.lifted_arm.str.contains('Slifted'))]
def s1(dl, coord, arm, stratum):
    r = s[(s.damage_level==dl)&(s.coord==coord)&(s.lifted_arm==arm)&(s.stratum==stratum)].iloc[0]; return r
for arm in ['chm13_to_hs37d5','cn1_to_hs37d5']:
    for st_ in ['all','contig_primary_1_22_X','lowmappability','segdups','contig_hs37d5_decoy','chrX_PAR','cmrg_genes','MHC','notdifficult']:
        r = s1('user','hs37d5',arm,st_); k=f"s1_{arm}_{st_}"
        N[k+'_d']=pct(r.delta_sensitivity_pp,3 if abs(r.delta_sensitivity_pp)<1 else 1); N[k+'_ci']=ci(r.delta_ci95_lo_pp, r.delta_ci95_hi_pp, 3 if abs(r.delta_sensitivity_pp)<1 else 1)
        N[k+'_errd']=f"{r.error_rate_direct_pct:.3f}"; N[k+'_errl']=f"{r.error_rate_lifted_pct:.3f}"; N[k+'_sensd']=f"{r.sens_direct_pct:.2f}"; N[k+'_sensl']=f"{r.sens_lifted_pct:.2f}"; N[k+'_n']=f"{int(r.n_reads):,}"
    r = s1('untreated','hs37d5',arm,'contig_primary_1_22_X'); N[f's1_{arm}_untreated_d']=pct(r.delta_sensitivity_pp,3); N[f's1_{arm}_untreated_sensd']=f"{r.sens_direct_pct:.2f}"
sg = rd('fig_data/sim_stratum_correct_incorrect.tsv'); u = sg[(sg.damage_level=='user')&(sg.coord=='hs37d5')]
for r in u[u.stratum.isin(['segdups','lowmappability','cmrg_genes','notdifficult','contig_primary_1_22_X','cds'])].itertuples():
    N[f's1c_{r.arm}_{r.stratum}_dc']=f"{int(r.d_correct):+,}".replace('-','−'); N[f's1c_{r.arm}_{r.stratum}_di']=f"{int(r.d_incorrect):+,}".replace('-','−')
ma = rd('tables/sim/sim_mapping_accuracy.tsv'); x = ma[(ma.simulator=='project_simulator')&(ma.damage_level=='user')&(ma.read_set=='gw')&(ma.coord=='hs37d5')&(ma.stratum=='all')&(ma.read_length_bin_bp=='all')&(ma.mapq_min==25)&(ma.arm=='direct_hs37d5')]
N['s1_own_sens_direct']=f"{x.sensitivity_pct.iloc[0]:.2f}"
# --- S2
ds = rd('tables/sim/sim_depth_series.tsv'); b = ds[(ds.stratum=='all')&(ds.truthset=='v4.2.1_x_cds50')&(ds.vtype=='SNV+INDEL')]
def s2(anc, dl, coord, arm, depth, callset, ml='allele'):
    return b[(b.ancientiser==anc)&(b.damage_level==dl)&(b.coord==coord)&(b.arm==arm)&(b.depth_label==depth)&(b.callset==callset)&(b.match_level==ml)].iloc[0]
def put(k, r): N[k]=pct(r.rel_change_errors_vs_direct_pct); N[k+'_ci']=ci(r.rel_change_ci95_lo_pct, r.rel_change_ci95_hi_pct)
for arm in ['chm13_to_hs37d5','cn1_to_hs37d5']:
    for dep in ['full','20x','10x','5x','2x']: put(f's2_user_{arm}_{dep}_q30', s2('gargammel','user','hs37d5',arm,dep,'qual30'))
    put(f's2_user_{arm}_full_nodepth', s2('gargammel','user','hs37d5',arm,'full','projectqc_nodepth'))
    put(f's2_user_{arm}_full_pqc', s2('gargammel','user','hs37d5',arm,'full','projectqc','genotype'))
    put(f's2_user_{arm}_full_q30_gt', s2('gargammel','user','hs37d5',arm,'full','qual30','genotype'))
    put(f's2_untreated_{arm}_full_q30', s2('gargammel_25pct_pairs','untreated','hs37d5',arm,'full','qual30'))
    put(f's2_none_{arm}_full_q30', s2('gargammel_25pct_pairs','none','hs37d5',arm,'full','qual30'))
for arm in ['chm13_to_grch38','cn1_to_grch38']: put(f's2_user_{arm}_full_nodepth', s2('gargammel','user','grch38',arm,'full','projectqc_nodepth'))
r = s2('gargammel','user','hs37d5','direct_hs37d5','full','qual30'); N['s2_direct_full_depth']=f"{r.mean_target_depth_x:.1f}"; N['s2_direct_full_recall']=f"{r.recall:.3f}"; N['s2_direct_full_prec']=f"{r.precision:.3f}"
for dep in ['20x','10x','5x','2x']: N[f's2_direct_{dep}_recall']=f"{s2('gargammel','user','hs37d5','direct_hs37d5',dep,'qual30').recall:.3f}"
r = s2('gargammel','user','hs37d5','direct_hs37d5','full','projectqc','genotype'); N['s2_direct_full_pqc_recall']=f"{r.recall:.2f}"
N['s2_untreated_depth']=f"{s2('gargammel_25pct_pairs','untreated','hs37d5','direct_hs37d5','full','qual30').mean_target_depth_x:.1f}"
N['s2_none_depth']=f"{s2('gargammel_25pct_pairs','none','hs37d5','direct_hs37d5','full','qual30').mean_target_depth_x:.1f}"
vs = rd('fig_data/sim_s2_strata.tsv')
for r in vs[vs.stratum.isin(['cds_x_lowmappability','cds_x_segdups','cds_x_notdifficult'])].itertuples():
    k=f"s2s_{r.arm}_{r.stratum}"; N[k]=pct(r.rel_change_errors_vs_direct_pct,1); N[k+'_ci']=ci(r.rel_change_ci95_lo_pct, r.rel_change_ci95_hi_pct,1)
rt = rd('tables/sim/sim_runtime.tsv').set_index('step')
N['rt_lift_pct_min']=f"{rt.loc[rt.index.str.contains('wrapper_deferred'),'lift_cpu_pct_of_source_mapping_cpu'].min():.1f}"; N['rt_lift_pct_max']=f"{rt.loc[rt.index.str.contains('wrapper_deferred'),'lift_cpu_pct_of_source_mapping_cpu'].max():.1f}"
N['rt_route_pct_min']=f"{rt.loc[rt.index.str.contains('wrapper_deferred'),'t2t_route_cpu_pct_of_direct_target_cpu'].min():.0f}"; N['rt_route_pct_max']=f"{rt.loc[rt.index.str.contains('wrapper_deferred'),'t2t_route_cpu_pct_of_direct_target_cpu'].max():.0f}"
N['rt_rss_max']=f"{rt.max_rss_gib.max():.1f}"
json.dump(N, open('numbers/N_part2.json','w'), ensure_ascii=False); print(len(N))
print({k:v for k,v in N.items() if k.startswith(('s1_chm13_to_hs37d5_contig_primary','s1_cn1_to_hs37d5_contig_primary','s2_user_chm13_to_hs37d5','rt_','s1c_cn1_to_hs37d5_seg','exome_','enq_','reads_'))})

# %% cell 311: Computing manuscript numbers, part 3
a = rd('tables/var/var_arm_site_summary_by_contig_scope.tsv')
for r in a.itertuples():
    sc_ = 'all' if r.contig_scope=='all_contigs' else ('chr' if r.contig_scope.startswith('primary') else 'other')
    N[f'var_{r.arm}_{sc_}_n']=f"{int(r.n_sites):,}"; N[f'var_{r.arm}_{sc_}_known']=f"{r.pct_known_1kg:.2f}"; N[f'var_{r.arm}_{sc_}_segdup']=f"{r.pct_in_segdups:.1f}"
pw = rd('tables/var/var_arm_pairwise.tsv'); q = pw[(pw.library_set=='primary24')&(pw.tier=='high')]
for r in q.itertuples():
    if r.arm_a.endswith('direct') and r.metric in ('n_shared','n_private_a','n_private_b','pct_of_a_shared','pct_genotype_concordance','n_genotypes_passing_in_both_at_shared_sites'):
        N[f'varpw_{r.arm_b}_{r.metric}']= f"{r.value:.2f}" if 'pct' in r.metric else f"{int(r.value):,}"
print([m for m in q.metric.unique()])
b = rd('tables/var/var_library_paired_stats_primary_chromosomes.tsv')
for r in b.itertuples():
    k = f"varlib_{r.arm_test}_{'known' if 'known' in r.metric else 'npass'}"; d_ = 2 if 'known' in r.metric else 0
    N[k]=pct(r._9 if False else getattr(r,'median_paired_difference_test_minus_reference', np.nan), d_) if hasattr(r,'median_paired_difference_test_minus_reference') else None
print(b.columns.tolist())

# %% cell 313: Computing manuscript numbers, part 4
for _, r in b.iterrows():
    kind = 'known' if 'known' in r.metric else 'npass'; d_ = 2 if kind=='known' else 0; k = f"varlib_{r.arm_test}_{kind}"
    N[k]=pct(r.median_paired_difference_test_minus_reference, d_); N[k+'_ci']=ci(r.ci95_low, r.ci95_high, d_); N[k+'_p']=f"{r.wilcoxon_signed_rank_p:.1e}" if r.wilcoxon_signed_rank_p<0.01 else f"{r.wilcoxon_signed_rank_p:.2f}"
    N[k+'_up']=int(r.n_libraries_test_gt_reference); N[k+'_down']=int(r.n_libraries_test_lt_reference)
pv = rd('tables/var/var_private_sites_by_contig_class.tsv')
for _, r in pv.iterrows():
    arm = ('chm13' if 'chm13' in r.comparison else 'cn1'); dr = 'rem' if r.site_set.startswith('removed') else 'add'; cl_ = {'hs37d5_decoy_contig':'decoy','primary_chromosome':'chr','unplaced_or_unlocalized_contig':'unpl'}[r.contig_class]
    k=f"varpriv_{r.build}_{arm}_{dr}_{cl_}"; N[k+'_n']=f"{int(r.n_sites):,}"; N[k+'_pct']=f"{r.pct_of_site_set:.0f}"; N[k+'_known']=f"{r.pct_known_1kg:.1f}"; N[k+'_segdup']=f"{r.pct_in_segdups:.1f}"
cl = rd('tables/var/var_chm13_vs_hs37d5_classes.tsv'); c2 = cl[(cl.library_set=='primary24')&(cl.subclass=='ALL')]
for _, r in c2[c2.metric.isin(['n_sites','pct_known_1kg'])].iterrows():
    dr = 'chm13' if r.direction.startswith('CHM13') else ('hs37d5' if r.direction.startswith('hs37d5') else 'lift'); k=f"cls_{dr}_{r['class']}_{r.metric}"
    N[k]= f"{r.value:.1f}" if 'pct' in r.metric else f"{int(r.value):,}"

# %% cell 315: Computing manuscript numbers, part 5
# --- MHC
ms = rd('tables/mhc/mhc_paired_stats.tsv'); m = ms[(ms.library_set=='primary24')&(ms.unit=='MHC')]
def mh(arm, base, metric, d=2):
    r = m[(m.arm==arm)&(m.baseline==base)&(m.metric==metric)].iloc[0]
    return dict(v=pct(r.median_rel_diff_pct,d), ci=ci(r.boot95_low_pct, r.boot95_high_pct,d), i=int(r.n_improved), w=int(r.n_worse), t=int(r.n_tied), p=f"{r.wilcoxon_p:.1e}")
print(m.metric.unique())
for arm, base in [('chm13','grch38'),('cn1','grch38'),('cn1','chm13'),('chm13_to_grch38','grch38'),('cn1_to_grch38','grch38'),('chm13_to_hs37d5','hs37d5'),('cn1_to_hs37d5','hs37d5')]:
    for kk, vv in mh(arm, base, 'reads_conf_dedup').items(): N[f'mhc_reads_{arm}_vs_{base}_{kk}']=vv
mmet = [x for x in m.metric.unique() if 'mm_other' in x and 'shared' in x]; print(mmet)

# %% cell 319: Computing manuscript numbers, part 6
mk = 'mm_other_per_aligned_base[shared_reads_confident_in_all_8_arms]'
for arm, base in [('chm13','grch38'),('cn1','grch38'),('cn1','chm13')]:
    for kk, vv in mh(arm, base, mk, 1).items(): N[f'mhc_mm_{arm}_vs_{base}_{kk}']=vv
lb = rd('tables/mhc/mhc_lift_bed_overlap.tsv'); print(lb.columns.tolist()); print(lb.head(4).to_string())
nds = rd('tables/mhc/mhc_nodefer_paired_stats.tsv'); n1 = nds[(nds.library_set=='primary24')&(nds.unit=='MHC')]
for arm, base in [('chm13_to_grch38_nodefer_hd5','grch38'),('chm13_to_hs37d5_nodefer_hd5','hs37d5'),('chm13_to_grch38_nodefer_hd15','grch38')]:
    r = n1[(n1.arm==arm)&(n1.baseline==base)&(n1.metric=='reads_conf_dedup')].iloc[0]; N[f'nd_reads_{arm}']=pct(r.median_rel_diff_pct); N[f'nd_reads_{arm}_ci']=ci(r.boot95_low_pct, r.boot95_high_pct); N[f'nd_reads_{arm}_i']=int(r.n_improved)
    r = n1[(n1.arm==arm)&(n1.baseline==base)&(n1.metric=='mm_other_per_aligned_base')].iloc[0]; N[f'nd_mm_{arm}']=pct(r.median_rel_diff_pct,1); N[f'nd_mm_{arm}_w']=int(r.n_worse)
rm_ = rd('tables/mhc/mhc_nodefer_read_moves.tsv'); print(rm_.columns.tolist()); print(rm_.head(6).to_string(max_colwidth=30))
mg = rd('fig_data/mhc_gene_arms.tsv')
for r in mg.itertuples(): N[f'hla_{r.gene}_{r.arm}']=f"{int(r.reads):,}"
dq = rd('fig_data/mhc_dqa1_table4.tsv')
for r in dq[dq.rsid.isin(['rs3207966','rs1047985'])].itertuples(): N[f'dqa1_{r.rsid}_{r.arm}']=f"{r.pooled_read_derived_fraction:.2f}"; N[f'dqa1_{r.rsid}_{r.arm}_n']=f"{int(r.reads_derived)}/{int(r.reads_ancestral+r.reads_derived)}"
for a in ['chm13_absent_hs37d5','cn1_absent_hs37d5','chm13_absent_CN1','cn1_absent_CHM13']:
    N[f'newseq_{a}_med']=f"{sc.loc['pct_reads_'+a,'median']:.2f}"; N[f'newseq_{a}_min']=f"{sc.loc['pct_reads_'+a,'min']:.2f}"; N[f'newseq_{a}_max']=f"{sc.loc['pct_reads_'+a,'max']:.2f}"
sv = rd('tables/pipe/pipe_survey.tsv'); _p = sv[~sv.category.isin(['reference source','lift-over tool'])]
N['pipe_n'] = _p.pipeline_or_convention.str.replace(r' [23]\.x .*$', '', regex=True).nunique()  # nf-core/eager 2.x and 3.x counted once
# Referee revision (Dec 2026): precision of reads gained by lifting (simulation S1, gargammel, exome-like damage, Lindo300
# lengths, genome-wide reads, GRCh37, MAPQ>=25) and separate false-positive / false-negative changes (S2, QUAL>=30, allele level).
_sb = rd('tables/sim/sim_mapping_by_stratum.tsv')
_sb = _sb[(_sb.simulator=='gargammel')&(_sb.damage_level=='user')&(_sb.read_set=='gw')&(_sb.coord=='hs37d5')&(_sb.mapq_min==25)&(_sb.length_profile=='Lindo300')&(_sb.read_length_bin_bp=='all')]
_pv = _sb.set_index(['stratum','arm'])[['n_correct','n_incorrect']]
for _st, _k in [('notdifficult','nd'),('alldifficult','ad'),('segdups','sd'),('contig_primary_1_22_X','chr')]:
    for _a in ['chm13','cn1']:
        _d = _pv.loc[(_st, 'direct_hs37d5')]; _l = _pv.loc[(_st, f'{_a}_to_hs37d5')]
        _gc, _gi = int(_l.n_correct-_d.n_correct), int(_l.n_incorrect-_d.n_incorrect)
        N[f'gain_{_k}_{_a}_c'] = f"{_gc:,}".replace('-', '\u2212'); N[f'gain_{_k}_{_a}_i'] = f"{_gi:,}".replace('-', '\u2212')
        N[f'gain_{_k}_{_a}_pctwrong'] = f"{100*_gi/(_gc+_gi):.1f}" if _gc > 0 else 'n/a'
_ds = rd('fig_data/sim_s2_depth_series.tsv'); _ds = _ds[(_ds.callset=='qual30')]
_dir = _ds[_ds.arm.str.startswith('direct')].set_index(['ancientiser','damage_level','coord','depth_label'])
_lf = _ds[~_ds.arm.str.startswith('direct')].copy()
_lf['fp_dir'] = [_dir.loc[tuple(r)].fp for r in _lf[['ancientiser','damage_level','coord','depth_label']].values]
_lf['fp_rise_pct'] = 100*(_lf.fp-_lf.fp_dir)/_lf.fp_dir
_g37 = _lf[_lf.coord=='hs37d5']
N['s2_n_lifted_rows_37'] = len(_g37); N['s2_fp_rise_min'] = f"{_g37.fp_rise_pct.min():.1f}"; N['s2_fp_rise_max'] = f"{_g37.fp_rise_pct.max():.1f}"
N['s2_fp_up_37'] = int((_g37.d_fp_vs_direct>0).sum()); N['s2_fn_down_37'] = int((_g37.d_fn_vs_direct<0).sum())
_g38 = _lf[_lf.coord=='grch38']; N['s2_n_lifted_rows_38'] = len(_g38); N['s2_fp_up_38'] = int((_g38.d_fp_vs_direct>0).sum()); N['s2_fn_down_38'] = int((_g38.d_fn_vs_direct<0).sum())
print(_g37[['damage_level','arm','depth_label','fp','fp_dir','fp_rise_pct','d_fn_vs_direct']].to_string(index=False))
json.dump(N, open('numbers/N_part3.json','w'), ensure_ascii=False); print(len(N))

# %% cell 321 (first line only): freeze the number dictionary
json.dump(N, open('numbers/N_all.json','w'), ensure_ascii=False)

# %% cell 324: Reading CDS breadth values by depth threshold
d = rd('fig_data/cov_supp.tsv'); x = d[(d.region=='cds')&d.metric.isin(['bp_ge1x','bp_ge3x','bp_ge10x'])][['test_arm','metric','median_rel_diff_pct','rel_ci95_low','rel_ci95_high','n_gain','n_loss']]
print(x.round(3).to_string(index=False)); print(x.median_rel_diff_pct.max(), x.rel_ci95_high.max())

# %% cell 330: Checking HLA-DQA1 read counts by MAPQ filter
dq = pd.concat([rd('tables/mhc/mhc_dqa1_table4_by_arm.tsv'), rd('tables/mhc/mhc_nodefer_dqa1_table4.tsv')]).drop_duplicates(['arm','rsid','filter'])
x = dq[dq.rsid.isin(['rs3207966','rs1047985'])&dq.arm.isin(['hs37d5','chm13','cn1','grch38'])][['arm','rsid','filter','n_libraries_with_reads','reads_ancestral','reads_derived','pooled_read_derived_fraction']]
print(x.sort_values(['rsid','arm','filter']).to_string(index=False))
for r in x.itertuples():
    f = {'track_MAPQ25_BQ20_dedup':'q25','all_MAPQ_BQ20_dups_kept':'allq','excluded_MAPQlt25_BQ20_dups_kept':'lowq','replication_MAPQ30_BQ20_dups_kept':'q30'}[r.filter]
    N[f'dq_{r.rsid}_{r.arm}_{f}_frac']=f"{r.pooled_read_derived_fraction:.2f}"; N[f'dq_{r.rsid}_{r.arm}_{f}_der']=int(r.reads_derived); N[f'dq_{r.rsid}_{r.arm}_{f}_anc']=int(r.reads_ancestral)
json.dump(N, open('numbers/N_all.json','w'), ensure_ascii=False)

# %% cell 332: Recomputing no-defer lift read-move numbers
rm_ = rd('tables/mhc/mhc_nodefer_read_moves.tsv'); print(rm_.arm.unique(), rm_.library_set.unique(), rm_.source.unique(), rm_.direction.unique(), rm_.fate_in_other_arm.unique(), rm_.provenance.unique())
g = rm_[(rm_.library_set=='primary')&(rm_.arm=='chm13_to_grch38_nodefer_hd5')&(rm_.baseline=='grch38')]
print(g.groupby(['direction','fate_in_other_arm']).agg(n=('n_reads','sum'), mm=('mm_other','sum'), ab=('aligned_bases','sum')).assign(rate=lambda d: 100*d.mm/d.ab).to_string())
print(g.groupby('direction').agg(n=('n_reads','sum'), mm=('mm_other','sum'), ab=('aligned_bases','sum')).assign(rate=lambda d: 100*d.mm/d.ab))

# %% cell 334 (head): numbers of the no-defer experiment (values printed by cell 332 from mhc_nodefer_read_moves.tsv) and the
# share of the hs37d5 MHC covered by the defer-target BED
N = json.load(open('numbers/N_all.json'))
N.update({'nd_gain_n':'10,267','nd_gain_mm':'1.87','nd_ret_mm':'0.21','nd_conflict_n':'1,040','mhc_defer_frac':'91.7'})
lb = rd('tables/mhc/mhc_lift_bed_overlap.tsv'); r = lb[(lb.lift=='chm13_to_hs37d5')&(lb.bed=='defer_target')&(lb.unit=='MHC')].iloc[0]; assert abs(r.frac_in_bed-0.9166)<1e-4

# %% later additions: exome 3' G>A summary; thousands separators for read counts
import re
q = pd.read_csv('tables/existing/adna_qc__adna_qc_summary.tsv', sep='\t'); ex = q[q['sample'].str.startswith('Lindo')]
N['ex_ga3_min']=f"{ex.GtoA_3p_pos1.min()*100:.1f}"; N['ex_ga3_med']=f"{ex.GtoA_3p_pos1.median()*100:.1f}"; N['ex_ga3_max']=f"{ex.GtoA_3p_pos1.max()*100:.1f}"
for k, v in list(N.items()):
    if k.startswith(('dq_','hla_','dqa1_')) and isinstance(v, str) and re.fullmatch(r'\d{4,}', v): N[k] = f"{int(v):,}"
    elif k.startswith(('dq_','hla_','dqa1_')) and isinstance(v, int) and v >= 1000: N[k] = f"{v:,}"
json.dump(N, open('numbers/N_all.json','w'), ensure_ascii=False, indent=0)
print('numbers:', len(N))

# %% follow-up: duplicate-rule sensitivity and chrX PAR / chrY losses (coverage track, round 2)
import json, numpy as np, pandas as pd
rd = lambda f: pd.read_csv(f, sep='\t')
N = json.load(open('numbers/N_all.json'))
sgn = lambda v, d=2: (f"{v:+.{d}f}").replace('-', '−')
s = rd('tables/cov/cov_dedup_sensitivity_summary.tsv'); p24 = s[s.library_group == 'primary24']
N['dedup_n_cmp'] = len(p24); N['dedup_n_robust'] = int(p24.verdict.str.startswith('robust').sum())
N['dedup_n_signchange'] = int(p24.verdict.str.startswith('NOT robust').sum())
N['dedup_n_other'] = N['dedup_n_cmp'] - N['dedup_n_robust'] - N['dedup_n_signchange']
for mt, k in (('bp_ge1x', 'breadth'), ('aligned_bases_bp', 'depth')):
    q = p24[p24.metric == mt]; N[f'dedup_{k}_n'] = len(q); N[f'dedup_{k}_robust'] = int(q.verdict.str.startswith('robust').sum())
N['dedup_breadth_maxshift'] = f"{p24[p24.metric == 'bp_ge1x'].max_abs_shift_vs_markdup_pct_points.max():.3f}"
g = p24[(p24.test_arm == 'chm13_to_hs37d5') & (p24.ref_arm == 'hs37d5') & (p24.region == 'primary_chr1-22_X_Y') & (p24.metric == 'aligned_bases_bp')].iloc[0]
assert g.verdict.startswith('NOT robust')
N['dedup_flip_markdup'] = sgn(g.median_rel_diff_pct_markdup, 3); N['dedup_flip_nodedup'] = sgn(g.median_rel_diff_pct_nodedup, 3); N['dedup_flip_fragdedup'] = sgn(g.median_rel_diff_pct_fragdedup, 3)
rl = rd('tables/cov/cov_dedup_readlen.tsv'); q = rl[(rl.arm == 'hs37d5') & (~rl.library.str.startswith('Brazil'))]
N['dedup_frag_ratio_med'] = f"{(q.reads_kept_fragdedup / q.reads_kept_markdup).median():.2f}"; N['dedup_frag_ratio_max'] = f"{(q.reads_kept_fragdedup / q.reads_kept_markdup).max():.2f}"
N['dedup_full_len_med'] = f"{q.pct_reads_full_length.median():.1f}"
fd = p24[(p24.comparison_family == 'lifted_vs_direct_same_coordinates') & p24.region.isin(['primary_chr1-22_X_Y', 'cds', 'cds_x_lowmappability', 'cds_x_segdups', 'lowmappability', 'segdups', 'MHC', 'chrX_PAR', 'chrY'])]
fd = fd.melt(id_vars=['test_arm', 'ref_arm', 'region', 'metric', 'verdict'], value_vars=['median_rel_diff_pct_markdup', 'median_rel_diff_pct_nodedup', 'median_rel_diff_pct_fragdedup'], var_name='dedup_rule', value_name='median_rel_diff_pct')
fd['dedup_rule'] = fd.dedup_rule.str.replace('median_rel_diff_pct_', '', regex=False); fd.to_csv('fig_data/cov_dedup_sensitivity.tsv', sep='\t', index=False)

m = rd('tables/cov/cov_par_chrY_mechanisms.tsv'); a = m[(m.library_set == 'primary24') & (m.record == 'read_fate')].copy()
a['cls'] = a.mechanism.str.extract(r'^(TOTAL: lost|TOTAL: gained|TOTAL: reads confident in the direct arm|TOTAL: reads confident in the lifted arm|lost 1a|lost 1b|lost 1c|lost 1d|lost 2)')[0]
t = a.dropna(subset=['cls']).groupby(['test_arm', 'region', 'cls']).n_reads.sum().unstack('cls').fillna(0).reset_index()
t = t[t.region.isin(['chrX_PAR1', 'chrX_PAR2', 'chrY_XTR', 'chrY_ampliconic', 'chrY_other'])]
lab = {'lost 1a': 'No chain block; read confident on T2T', 'lost 1b': 'No chain block; read MAPQ < 25 on T2T', 'lost 1c': 'T2T places the read on chrX', 'lost 1d': 'T2T places the read on an autosome', 'lost 2': 'Lifted to another region'}
rows = []
for _, r in t.iterrows():
    for c, l in lab.items():
        rows.append(dict(test_arm=r.test_arm, region=r.region, mechanism=l, n_reads=int(r.get(c, 0)), pct_of_direct_confident=100 * r.get(c, 0) / r['TOTAL: reads confident in the direct arm'], reads_direct=int(r['TOTAL: reads confident in the direct arm']), reads_lost=int(r['TOTAL: lost']), reads_gained=int(r['TOTAL: gained'])))
pf = pd.DataFrame(rows); pf.to_csv('fig_data/cov_par_fate.tsv', sep='\t', index=False)
def fate(arm, reg): return t[(t.test_arm == arm) & (t.region == reg)].iloc[0]
for arm, k in (('chm13_to_grch38', 'c13_38'), ('cn1_to_hs37d5', 'cn1_37')):
    r = fate(arm, 'chrX_PAR1')
    N[f'par_{k}_lost_pct'] = f"{100 * r['TOTAL: lost'] / r['TOTAL: reads confident in the direct arm']:.1f}"
    N[f'par_{k}_nochain_pct'] = f"{100 * (r['lost 1a'] + r['lost 1b']) / r['TOTAL: lost']:.1f}"
mtab = m[(m.record == 'mechanism_test') & (m.test == 'bp of source chrX_PAR1 without any chain block')]
for arm, k in (('chm13_to_grch38', 'c13_38'), ('cn1_to_hs37d5', 'cn1_37'), ('chm13_to_hs37d5', 'c13_37'), ('cn1_to_grch38', 'cn1_38')):
    N[f'par_{k}_src_nochain_pct'] = f"{mtab[mtab.test_arm == arm].pct.iloc[0]:.1f}"
ya = t[t.region == 'chrY_ampliconic']; yo = t[t.region == 'chrY_other']
la = 100 * ya['TOTAL: lost'] / ya['TOTAL: reads confident in the direct arm']; N['chrY_amp_lost_min'] = f"{la.min():.1f}"; N['chrY_amp_lost_max'] = f"{la.max():.1f}"
ua = 100 * (ya['lost 1a'] + ya['lost 1b']) / ya['TOTAL: lost']; N['chrY_amp_nochain_min'] = f"{ua.min():.0f}"; N['chrY_amp_nochain_max'] = f"{ua.max():.0f}"
lo = 100 * yo['TOTAL: lost'] / yo['TOTAL: reads confident in the direct arm']; N['chrY_other_lost_min'] = f"{lo.min():.1f}"; N['chrY_other_lost_max'] = f"{lo.max():.1f}"
uo = 100 * yo['lost 1d'] / yo['TOTAL: lost']; N['chrY_other_autosome_min'] = f"{uo.min():.0f}"; N['chrY_other_autosome_max'] = f"{uo.max():.0f}"

fx = rd('tables/cov/cov_par_fix_test_summary.tsv'); f1 = fx[(fx.library_group == 'primary24') & fx.region.isin(['chrX_PAR', 'chrY']) & (fx.metric == 'bp_ge1x')]
f1.to_csv('fig_data/cov_par_fix.tsv', sep='\t', index=False)
def fv(arm, reg, rs): return f1[(f1.test_arm == arm) & (f1.region == reg) & (f1.read_set == rs)].iloc[0]
for arm, k in (('chm13_to_grch38', 'c13_38'), ('cn1_to_hs37d5', 'cn1_37')):
    r = fv(arm, 'chrX_PAR', 'fix2_PAR_patched_chain'); N[f'fix2_{k}_par'] = sgn(r.median_rel_diff_pct); N[f'fix2_{k}_par_ci'] = f"{sgn(r.rel_ci95_low)} to {sgn(r.rel_ci95_high)}"
x1 = f1[f1.read_set == 'fix1_unliftable_reads_take_direct_record']
N['fix1_par_min'] = sgn(x1[x1.region == 'chrX_PAR'].median_rel_diff_pct.min()); N['fix1_par_max'] = sgn(x1[x1.region == 'chrX_PAR'].median_rel_diff_pct.max())
N['fix1_chrY_min'] = sgn(x1[x1.region == 'chrY'].median_rel_diff_pct.min()); N['fix1_chrY_max'] = sgn(x1[x1.region == 'chrY'].median_rel_diff_pct.max())
rc = rd('tables/cov/cov_par_fix_relift_check.tsv'); assert (rc.reads_compared == rc.relift_original_chain_identical_to_final_bam).all()
N['fix_n_lib'] = int(rc.library.nunique())

sx = rd('tables/cov/cov_sex_metrics_by_arm.tsv'); pr = sx[~sx.library.str.startswith('Brazil')]
l = pr[pr.arm_kind == 'lifted']; l.to_csv('fig_data/cov_sex_metrics.tsv', sep='\t', index=False)
for arm, k in (('chm13_to_hs37d5', 'c13_37'), ('cn1_to_hs37d5', 'cn1_37'), ('chm13_to_grch38', 'c13_38'), ('cn1_to_grch38', 'cn1_38')):
    q = l[l.arm == arm]; N[f'sex_{k}_Ry'] = sgn(q.R_y_rel_change_vs_direct_pct.median(), 1); N[f'sex_{k}_changes'] = int(q.sex_call_changes_vs_direct.astype(str).str.lower().eq('true').sum())
cc = pr.groupby('arm').sex_call_project_rule.value_counts().unstack().fillna(0).astype(int)
for arm in ('hs37d5', 'grch38', 'chm13', 'cn1', 'chm13_to_grch38', 'cn1_to_grch38'):
    N[f'sexcall_{arm}'] = f"{cc.loc[arm, 'F']} female, {cc.loc[arm, 'M']} male, {cc.loc[arm, 'ambiguous']} ambiguous"

idx = rd('wb/_index.tsv'); idx = idx[~idx.sheet.str.match(r'T(36|37|38|39|40)_')]
new = [('T36_dedup_sensitivity', s, 'Duplicate-rule sensitivity: every headline coverage comparison under samtools markdup (5-prime position and strand), no duplicate removal, and fragment-level removal (start and end); median relative difference, 95% CI, Wilcoxon P and a robustness verdict.', 'cov_dedup_sensitivity_summary.tsv (coverage follow-up)'),
       ('T37_PAR_chrY_read_fate', m, 'Read-level fate of reads lost or gained in chrX PAR and chrY after lifting (pooled read counts by library set, arm, region and mechanism) and mechanism tests (chain content, BED coverage).', 'cov_par_chrY_mechanisms.tsv (coverage follow-up)'),
       ('T38_PAR_chrY_chain_content', rd('tables/cov/cov_par_chrY_chain_content.tsv'), 'Content of the four lift-over chains in chrX PAR and chrY: source and target bases inside chain blocks by category.', 'cov_par_chrY_chain_content.tsv (coverage follow-up)'),
       ('T39_sex_metrics_by_arm', sx, 'Sex-chromosome read metrics per library and arm (technical metrics): X and Y read-density ratios, sex call by the project rule, change against direct mapping to the same build.', 'cov_sex_metrics_by_arm.tsv (coverage follow-up)'),
       ('T40_PAR_fix_test', fx, 'Test of two remedies for the chrX PAR and chrY losses: unliftable reads take the direct-target record (fix 1); PAR-patched chain (fix 2); lifted versus direct, median relative difference with 95% CI.', 'cov_par_fix_test_summary.tsv (coverage follow-up)')]
for sh, d, de, so in new:
    d.to_csv(f'wb/{sh}.tsv', sep='\t', index=False); idx.loc[len(idx)] = [sh, de, so, len(d), d.shape[1]]
idx.to_csv('wb/_index.tsv', sep='\t', index=False)
json.dump(N, open('numbers/N_all.json', 'w'), ensure_ascii=False, indent=0)
print('numbers:', len(N), '| workbook sheets:', len(idx))

# %% follow-up, part 2: details of the PAR1 and chrY read fates used in Supplementary Note 3
import json, pandas as pd
N = json.load(open('numbers/N_all.json')); rd = lambda f: pd.read_csv(f, sep='\t')
sgn = lambda v, d=1: (f"{v:+.{d}f}").replace('-', '−')
m = rd('tables/cov/cov_par_chrY_mechanisms.tsv'); a = m[(m.record == 'read_fate')].copy()
a['cls'] = a.mechanism.str.extract(r'^(TOTAL: lost|TOTAL: gained|TOTAL: reads confident in the direct arm|TOTAL: reads confident in the lifted arm|lost 1a|lost 1b|lost 1c|lost 1d|lost 2)')[0]
p = a[(a.library_set == 'primary24') & (a.region == 'chrX_PAR1')].dropna(subset=['cls']).groupby(['test_arm', 'cls']).n_reads.sum().unstack('cls').fillna(0)
for arm, k in (('chm13_to_grch38', 'c13_38'), ('cn1_to_hs37d5', 'cn1_37')):
    N[f'par_{k}_conf_nochain_pct'] = f"{100 * p.loc[arm, 'lost 1a'] / p.loc[arm, 'TOTAL: lost']:.1f}"; N[f'par_{k}_lowq_pct'] = f"{100 * p.loc[arm, 'lost 1b'] / p.loc[arm, 'TOTAL: lost']:.1f}"
ts = rd('tables/cov/cov_par_chain_target_side.tsv').set_index('pair')
N['par_c13_38_tgt_only_chrY_Mb'] = f"{ts.loc['chm13_to_grch38', 'only_from_T2T_chrY_PAR1'] / 1e6:.2f}"; N['par_c13_38_tgt_Mb'] = f"{ts.loc['chm13_to_grch38', 'target_chrX_PAR1_bp'] / 1e6:.2f}"
y = a[a.library_set.isin(['primary_male', 'primary_female']) & a.region.str.startswith('chrY') & a.mechanism.str.startswith('TOTAL: reads confident')]
yy = y.groupby(['library_set', 'test_arm', 'mechanism']).n_reads.sum().unstack('mechanism')
yy['net'] = 100 * (yy['TOTAL: reads confident in the lifted arm'] / yy['TOTAL: reads confident in the direct arm'] - 1)
N['chrY_male_n'] = int(a[a.library_set == 'primary_male'].n_libraries.iloc[0]); N['chrY_female_n'] = int(a[a.library_set == 'primary_female'].n_libraries.iloc[0])
N['chrY_male_net_min'] = sgn(yy.loc['primary_male', 'net'].min()); N['chrY_male_net_max'] = sgn(yy.loc['primary_male', 'net'].max())
for arm, k in (('chm13_to_hs37d5', 'c13_37'), ('cn1_to_hs37d5', 'cn1_37'), ('chm13_to_grch38', 'c13_38'), ('cn1_to_grch38', 'cn1_38')):
    N[f'chrY_female_net_{k}'] = sgn(yy.loc[('primary_female', arm), 'net'])
fx = rd('tables/cov/cov_par_fix_test_summary.tsv'); q = fx[(fx.library_group == 'primary24') & (fx.test_arm == 'chm13_to_grch38') & (fx.region == 'chrX_PAR') & (fx.metric == 'aligned_bases_bp') & (fx.read_set == 'fix2_PAR_patched_chain')].iloc[0]
N['fix2_c13_38_par_depth'] = sgn(q.median_rel_diff_pct, 2)
json.dump(N, open('numbers/N_all.json', 'w'), ensure_ascii=False, indent=0); print('numbers:', len(N))

# %% follow-up, part 3: checks prompted by an external review (analysis/review_checks), sheet renumbering
import json, os, pandas as pd
N = json.load(open('numbers/N_all.json')); rd = lambda f: pd.read_csv(f, sep='\t')
R = 'analysis/review_checks/tables/'
mn = lambda s: s.replace('-', '−')
dv = rd(R + 'review_divergence_per_library.tsv'); dv = dv[dv.metric == 'other_mm']
cc = dv[(dv.reference == 'cn1') & (dv.baseline == 'chm13')]
N['div_sets_n'] = int(dv.set.nunique())
N['div_cn1_chm13_lower_min'] = int(cc.groupby('set').rel.apply(lambda g: (g < 0).sum()).min())
N['div_cn1_chm13_lower_phrase'] = 'all 24' if N['div_cn1_chm13_lower_min'] == 24 else f"at least {N['div_cn1_chm13_lower_min']} of 24"
N['div_any_ci_above0'] = int((dv.rel_lo_block > 0).sum())
N['div_dedup_reads_med'] = f"{dv[dv.set == 'dedup_5p_hs37d5'].groupby('sample').n.first().median() / 1e6:.2f}"
N['div_all_reads_med'] = f"{dv[dv.set == 'all_reads_no_dedup'].groupby('sample').n.first().median() / 1e6:.1f}"
e = cc[(cc['sample'] == 'Enoque65') & (cc.set == 'dedup_5p_hs37d5')].iloc[0]
N['div_enq_cn1_chm13'] = mn(f"{e.rel:+.2f}"); N['div_enq_cn1_chm13_ci'] = mn(f"{e.rel_lo_block:+.2f} to {e.rel_hi_block:+.2f}")
nd = cc[cc.set == 'all_reads_no_dedup']; N['div_nodedup_cn1_chm13'] = mn(f"{nd.rel.median():+.2f}"); N['div_nodedup_cn1_chm13_ci_n'] = int((nd.rel_hi_block < 0).sum())
ls = rd(R + 'review_lift_symmetric_per_library.tsv')
lp = ls.groupby('lift')[['only_lifted', 'only_lifted_amb_others', 'only_direct', 'only_direct_amb_others', 'net', 'net_sym']].sum()
for lift, k in (('cn1_to_hs37d5', 'cn1_37'), ('cn1_to_grch38', 'cn1_38'), ('chm13_to_hs37d5', 'c13_37'), ('chm13_to_grch38', 'c13_38')):
    r = lp.loc[lift]
    N[f'lift_{k}_net_M'] = mn(f"{r.net / 1e6:+.2f}"); N[f'lift_{k}_netsym'] = mn(f"{int(r.net_sym):+,}")
    N[f'lift_{k}_amb_pct'] = f"{100 * r.only_lifted_amb_others / r.only_lifted:.0f}"
    N[f'lift_{k}_netsym_pct'] = f"{100 * r.net_sym / r.net:.1f}"
    N[f'lift_{k}_libs_net_gt0'] = int((ls[ls.lift == lift].net > 0).sum()); N[f'lift_{k}_libs_netsym_gt0'] = int((ls[ls.lift == lift].net_sym > 0).sum())
ld = rd(R + 'review_lift_decomposition_per_library.tsv'); lq = ld.groupby('lift')[['only_lifted', 'only_lifted_segdup_or_lowmap']].sum()
for lift, k in (('cn1_to_hs37d5', 'cn1_37'), ('cn1_to_grch38', 'cn1_38')):
    N[f'lift_{k}_seg_pct'] = f"{100 * lq.loc[lift, 'only_lifted_segdup_or_lowmap'] / lq.loc[lift, 'only_lifted']:.0f}"
u = ls.drop_duplicates('sample')
for r_ in ('hs37d5', 'grch38', 'chm13', 'cn1'): N[f'uniq_conf_{r_}_M'] = f"{u[f'unique_conf_{r_}'].sum() / 1e6:.2f}"
N['uniq_cn1_gt_chm13_n'] = int((u.unique_conf_cn1 > u.unique_conf_chm13).sum())
rows = []
for lift, r in lp.iterrows():
    rows += [dict(lift=lift, side='Only after lifting', other_refs='MAPQ < 25 on the three other references', reads=r.only_lifted_amb_others),
             dict(lift=lift, side='Only after lifting', other_refs='MAPQ ≥ 25 on another reference', reads=r.only_lifted - r.only_lifted_amb_others),
             dict(lift=lift, side='Only after direct mapping', other_refs='MAPQ < 25 on the three other references', reads=r.only_direct_amb_others),
             dict(lift=lift, side='Only after direct mapping', other_refs='MAPQ ≥ 25 on another reference', reads=r.only_direct - r.only_direct_amb_others)]
pd.DataFrame(rows).to_csv('fig_data/lift_only_reads.tsv', sep='\t', index=False)
lp.reset_index().to_csv('fig_data/lift_only_reads_net.tsv', sep='\t', index=False)
sd = rd(R + 'review_seed_Enoque65.tsv')
N['seed_enq_reads'] = '10,024,021'  # analysis/review_checks/README.md (seqtk sample -s11, fraction 0.0308)
N['seed_enq_loss_min'] = f"{-sd['pct_change'].max():.2f}"; N['seed_enq_loss_max'] = f"{-sd['pct_change'].min():.2f}"  # % of MAPQ>=25 reads lost with -l 32
N['seed_lost_deam'] = f"{sd.lost_deam_per_read.median():.2f}"; N['seed_ret_deam'] = f"{sd.shared_deam_per_read.median():.2f}"
N['seed_lost_other'] = f"{sd.lost_other_per_read.median():.2f}"; N['seed_ret_other'] = f"{sd.shared_other_per_read.median():.2f}"
N['seed_deam_ratio'] = f"{sd.lost_deam_per_read.median() / sd.shared_deam_per_read.median():.1f}"
pc = rd('tables/var/var_paralogue_artefact_calls.tsv'); po = rd('tables/var/var_paralogue_artefact_read_origin.tsv')
for s_, k in (('CFH GRCh37 1:196716319', 'cfh1'), ('CFH GRCh37 1:196716337', 'cfh2'), ('KRT14 GRCh37 17:39739599', 'krt14')):
    q = pc[(pc.site == s_) & (pc.library_set == 'primary24')].set_index('arm')
    for arm in ('hs37d5_direct', 'hs37d5_from_chm13', 'hs37d5_from_cn1', 'chm13_native'): N[f'para_{k}_{arm}'] = int(q.loc[arm, 'n_libraries_filter_passing_call'])
    o = po[(po.site == s_) & (po.allele_on_chm13 == 'alt')]; par = o[o.hs37d5_locus != s_.split()[0]]
    N[f'para_{k}_paralogue_pct'] = f"{100 * par.n_reads.sum() / o.n_reads.sum():.0f}"; N[f'para_{k}_paralogue_conf_reads'] = int(par[par.hs37d5_mapq == 'mapq_ge25'].n_reads.sum())
    N[f'para_{k}_paralogue'] = par.hs37d5_locus.iloc[0]
pa = pd.concat([pc.assign(part='calls'), po.assign(part='read_origin')])
idx = rd('wb/_index.tsv')
new = [('T90_lift_decomposition', ls, 'Reads confident (MAPQ>=25) only after lifting and only after direct mapping to the same build, per library and lift route, split by whether the three other references place them with MAPQ>=25; net gain before and after this symmetric filter; reads confident in exactly one of the four direct references.', 'analysis/review_checks/code/join_lift_sym.py'),
       ('T92_paralogue_artefacts', pa, 'Paralogue artefacts at CFH and KRT14: libraries with a filter-passing call by route, pooled reads and, for reads carrying the CHM13 variant allele, the locus and mapping quality of the same reads on direct GRCh37 mapping. Technical evidence only; no clinical annotation.', 'analysis/variants/code (read tracing)'),
       ('T91_seed_untreated', sd, 'bwa aln seed length 32 vs 1024 on 10,024,021 untreated Enoque65 reads, four references: MAPQ>=25 yield, reads lost and gained, damage-type and other mismatches of lost versus retained reads.', 'analysis/review_checks/code/seed_compare.py')]
for sh, d, de, so in new:
    d.to_csv(f'wb/{sh}.tsv', sep='\t', index=False); idx.loc[len(idx)] = [sh, de, so, len(d), d.shape[1]]
idx = idx.reset_index(drop=True)
ren = {s: f"T{i + 1:02d}_" + s.split('_', 1)[1] for i, s in enumerate(idx.sheet)}
for s, n in ren.items():
    N['tab_' + s.split('_', 1)[1]] = int(n[1:3])
    if s != n: os.replace(f'wb/{s}.tsv', f'wb/{n}.tsv.tmp')
for s, n in ren.items():
    if os.path.exists(f'wb/{n}.tsv.tmp'): os.replace(f'wb/{n}.tsv.tmp', f'wb/{n}.tsv')
idx['sheet'] = idx.sheet.map(ren); idx.to_csv('wb/_index.tsv', sep='\t', index=False)
keep = set(idx.sheet) | {'_index'}
for f in os.listdir('wb'):
    if f.endswith('.tsv') and f[:-4] not in keep: os.remove(f'wb/{f}')
N['NTAB'] = len(idx)
json.dump(N, open('numbers/N_all.json', 'w'), ensure_ascii=False, indent=0); print('numbers:', len(N), 'sheets:', len(idx))
gl = rd('tables/existing/newregions__gained_loci_by_cohort.tsv')
for b in ('chm13', 'cn1'):
    for coh, k in (('all_26_matching_paper', '26'), ('primary_raw_24', '24')):
        q = gl[(gl.reference == b) & (gl.cohort == coh)].set_index('status').loci_meeting_criteria_in_cohort
        N[f'gained_{b}_{k}'] = int(q['ALL_GAINED_GENES']); N[f'gained_{b}_both_{k}'] = int(q['gained_both'])
json.dump(N, open('numbers/N_all.json', 'w'), ensure_ascii=False, indent=0)

# %% follow-up, part 4: numbers added after an internal editorial review (December 2026)
N = json.load(open('numbers/N_all.json')); rd = lambda f: pd.read_csv(f, sep='\t')
# CMRG genes with a pooled CDS breadth gain of at least 1 point after lifting (both targets)
dg = rd('tables/difficult_gene_breadth_changes.tsv')
for src, k in (('chm13', 'chm13'), ('cn1', 'cn1')):
    x = dg[dg.comparison.isin([f'{src}_to_hs37d5 vs hs37d5', f'{src}_to_grch38 vs grch38']) & dg.CMRG & (dg.pooled24_diff_pct_ge1x >= 1)]
    N[f'cmrg_{k}_ngenes'] = int(x.gene.nunique()); N[f'cmrg_{k}_min'] = f"{x.pooled24_diff_pct_ge1x.min():.0f}"; N[f'cmrg_{k}_max'] = f"{x.pooled24_diff_pct_ge1x.max():.0f}"
    assert not (dg[dg.comparison.isin([f'{src}_to_hs37d5 vs hs37d5', f'{src}_to_grch38 vs grch38']) & dg.CMRG].pooled24_diff_pct_ge1x <= -1).any()
# false positives and false negatives behind the change in variant errors (QUAL >= 30, allele level, GRCh37)
ds = rd('tables/sim/sim_depth_series.tsv'); b = ds[(ds.stratum == 'all') & (ds.truthset == 'v4.2.1_x_cds50') & (ds.vtype == 'SNV+INDEL') & (ds.coord == 'hs37d5') & (ds.callset == 'qual30') & (ds.match_level == 'allele') & (ds.ancientiser == 'gargammel') & (ds.damage_level == 'user')]
for dep in ('full', '10x'):
    for arm, k in (('direct_hs37d5', 'direct'), ('chm13_to_hs37d5', 'chm13'), ('cn1_to_hs37d5', 'cn1')):
        r = b[(b.arm == arm) & (b.depth_label == dep)].iloc[0]
        N[f's2_fp_{dep}_{k}'] = f"{int(r.fp):,}"; N[f's2_fn_{dep}_{k}'] = f"{int(r.fn):,}"; N[f's2_prec_{dep}_{k}'] = f"{r.precision:.4f}"
# indels, CN1 versus CHM13 (main read set)
iv = rd('analysis/review_checks/tables/review_divergence_per_library.tsv'); iv = iv[(iv['set'] == 'dedup_5p_hs37d5') & (iv.metric == 'indels') & (iv.reference == 'cn1') & (iv.baseline == 'chm13')]
N['div_indels_cn1_vs_chm13_nlower'] = int((iv.rel < 0).sum()); N['div_indels_cn1_vs_chm13_nabove'] = int((iv.rel_lo_block > 0).sum())
# paralogue artefacts: share of variant-allele reads placed with mapping quality >= 25 at the paralogue
po = rd('tables/var/var_paralogue_artefact_read_origin.tsv')
for s_, k in (('CFH GRCh37 1:196716319', 'cfh1'), ('CFH GRCh37 1:196716337', 'cfh2'), ('KRT14 GRCh37 17:39739599', 'krt14')):
    o_ = po[(po.site == s_) & (po.allele_on_chm13 == 'alt')]; par = o_[(o_.hs37d5_locus != s_.split()[0]) & (o_.hs37d5_mapq == 'mapq_ge25')]
    N[f'para_{k}_paralogue_conf_pct'] = f"{100 * par.n_reads.sum() / o_.n_reads.sum():.0f}"
# misplacement in simulation: fold change of the error rate among aligned reads, chromosomes 1-22 and X
sp = rd('tables/sim/sim_mapping_paired.tsv'); s = sp[(sp.simulator == 'gargammel') & (sp.read_set == 'gw') & (sp.mapq_min == 25) & (~sp.lifted_arm.str.contains('Slifted')) & (sp.damage_level == 'user') & (sp.coord == 'hs37d5') & (sp.stratum == 'contig_primary_1_22_X')]
for arm, k in (('chm13_to_hs37d5', 'chm13'), ('cn1_to_hs37d5', 'cn1')):
    r = s[s.lifted_arm == arm].iloc[0]; N[f's1_err_fold_{k}'] = f"{r.error_rate_lifted_pct / r.error_rate_direct_pct:.1f}"
json.dump(N, open('numbers/N_all.json', 'w'), ensure_ascii=False, indent=0)
