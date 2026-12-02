#!/usr/bin/env python3
"""Part C: bring the existing CHM13-native calls into GRCh37 coordinates and compare them with the direct hs37d5 calls.

Usage: var_40_chm13_vs_hs37d5.py <outdir> [threads]
Inputs: R/full/vc/chm13/chm13.genotypes.filtered.tsv.gz (existing CHM13 call set, 12_call_variants.py),
        vc/hs37d5_direct/hs37d5_direct.genotypes.filtered.tsv.gz (this track), chain chm13v2-hs37d5,
        R/results/variants/annotated_sites.tsv.gz (VEP + ClinVar 2022 + 1000G-T2T on CHM13),
        <B dir>/hs37d5.sites_annotated.tsv.gz (1000G phase 3 + GIAB strata on hs37d5).
Lift: CrossMap vcf (the documented tool; its REF==ALT and Unmap counts are logged) plus a chain-block lift
(var_chainlift) that keeps what CrossMap drops, so every site gets a cause.
Cause of a high-tier site of one reference that has no high-tier partner on the other (first match wins):
  absent_sequence        CHM13 site in CHM13 sequence without GRCh37 counterpart (chain gap >=5 kb; pack stratum
                         absent_from_hs37d5); for hs37d5 sites: no CHM13 counterpart (contig class in subclass)
  not_liftable           no chain block covers the position (small gap / indel-scale) or the position has several images
  reference_allele_flip  the other reference carries the called allele (a homozygous non-reference genotype against
                         one reference is homozygous reference against the other, so no variant record exists there)
  paralogue_segdup       liftable, same reference allele, and the site lies in a segmental duplication on either
                         assembly (GIAB v3.6 segdups; CHM13 SD track) or the hs37d5 position has >1 CHM13 image
  other                  liftable, same reference allele, unique sequence; subclass says what the other call set has
"""
import sys, os, gzip, io, collections
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import var_lib as V, var_chainlift as CL

out = sys.argv[1]; T = int(sys.argv[2]) if len(sys.argv) > 2 else 16
os.makedirs(out, exist_ok=True)
R, WS = V.R, V.WS
BS, BT = f'{WS}/chainblocks/chm13_hs37d5.by_source.bed', f'{WS}/chainblocks/chm13_hs37d5.by_target.bed'

g13 = V.load_gt(f'{R}/full/vc/chm13/chm13.genotypes.filtered.tsv.gz')
g37 = V.load_gt(f'{WS}/vc/hs37d5_direct/hs37d5_direct.genotypes.filtered.tsv.gz')
anyrow37 = set(g37.key); anyrow13 = set(g13.key)

# ---- documented lift with CrossMap (all CHM13 sites passing in >=1 of the 26 libraries)
cm = f'{out}/chm13_pass_sites.on_hs37d5.crossmap.vcf'
V.sh(f"CrossMap vcf --chromid s {R}/chains_full/chm13v2-hs37d5.chain {R}/full/vc/chm13/chm13.pass_sites.vcf.gz {V.FA['hs37d5']} {cm} > {out}/crossmap_chm13_to_hs37d5.log 2>&1")
cm_fail = collections.Counter(l.rstrip('\n').split('\t')[-1] for l in open(cm + '.unmap') if not l.startswith('#'))
cm_n = sum(1 for l in open(cm) if not l.startswith('#'))

ann13 = pd.read_csv(f'{R}/results/variants/annotated_sites.tsv.gz', sep='\t', low_memory=False)
ann13 = ann13[ann13.caller == 'chm13'].assign(key=lambda d: d.chrom + ':' + d.pos.astype(str) + ':' + d.ref + ':' + d.alt).set_index('key')
a37 = pd.read_csv(f'{WS}/B/hs37d5.sites_annotated.tsv.gz', sep='\t', dtype={'chrom': str}, low_memory=False)
a37 = a37[a37.arm == 'hs37d5_direct'].set_index('key')

# ---- VEP on the hs37d5 direct sites (same options as 13_annotate_variants.py, GRCh37 GFF + current ClinVar)
vv = f'{out}/hs37d5_direct.sites.forvep.vcf'
order = {l.split()[0]: i for i, l in enumerate(open(V.FA['hs37d5'] + '.fai'))}
with open(vv, 'w') as f:
    f.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    for r in a37.reset_index().assign(o=lambda d: d.chrom.map(order)).sort_values(['o', 'pos']).itertuples():
        f.write(f'{r.chrom}\t{r.pos}\t{r.key}\t{r.ref}\t{r.alt}\t.\t.\t.\n')
vo = f'{out}/hs37d5_direct.sites.vep.tsv'
V.sh(f"vep -i {vv} -o {vo} --tab --force_overwrite --fork {T} --gff {WS}/res/gencode.v35lift37.b37.vep.gff3.gz "
     f"--fasta {V.FA['hs37d5']} --symbol --biotype --canonical --hgvs --pick --no_stats "
     f"--custom {WS}/res/clinvar_GRCh37.vcf.gz,ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN "
     f"--fields Uploaded_variation,Location,Allele,SYMBOL,BIOTYPE,Consequence,IMPACT,HGVSc,HGVSp,ClinVar_CLNSIG,ClinVar_CLNREVSTAT,ClinVar_CLNDN 2> {out}/vep_hs37d5.log")
hdr, recs = None, []
for l in open(vo):
    if l.startswith('##'):
        continue
    p = l.rstrip('\n').split('\t')
    if l.startswith('#'):
        hdr = [x.lstrip('#') for x in p]
    else:
        recs.append(p)
vep37 = pd.DataFrame(recs, columns=hdr).replace('-', np.nan).drop_duplicates('Uploaded_variation').set_index('Uploaded_variation')

def clin_class(x):
    if not isinstance(x, str) or x in ('', '-'):
        return 'not_in_clinvar'
    lo = x.lower()
    if 'conflicting' in lo: return 'conflicting'
    if 'athogenic' in x: return 'P_LP'
    if 'uncertain' in lo: return 'VUS'
    if 'benign' in lo: return 'B_LB'
    return 'other_clinvar'

def strata_flags(df, build, names):
    beds = {n: f'{V.PACK}/{build}/strata/{n}.bed' for n in names}
    return V.intersect_flags(df, beds)

rows, site_rows = [], []
for ls, libs in (('primary24', V.PRIMARY), ('all26', V.LIBS)):
    c = V.site_table(g13, libs); h = V.site_table(g37, libs)
    hk = h.set_index('key'); hi37 = set(h.key[h.tier == 'high']); hi13 = set(c.key[c.tier == 'high'])
    pos37 = set(zip(h.chrom[h.tier == 'high'], h.pos[h.tier == 'high']))
    # ------------------------------------------------------------ CHM13 -> hs37d5
    C = c[c.tier == 'high'].reset_index(drop=True)
    X = V.cross_assembly_state(C, CL.lift(C, BS), V.FA['chm13'], V.FA['hs37d5'])
    X = strata_flags(X, 'chm13', ['absent_from_hs37d5', 'segdups', 'SD_T2T', 'lowmappability', 'censat', 'cds'])
    img = pd.DataFrame({'chrom': X.o_chrom.fillna('NA'), 'pos': X.o_pos.fillna(1).astype(int)})
    img = V.intersect_flags(img, {'seg37': f'{V.PACK}/hs37d5/strata/segdups.bed'})
    X['hs37d5_segdup_at_image'] = np.where(X.n_hits == 1, img.seg37, 0)
    # number of CHM13 images of the hs37d5 position (collapsed duplication on GRCh37)
    back = CL.lift(pd.DataFrame({'chrom': X.o_chrom[X.n_hits == 1].values, 'pos': X.o_pos[X.n_hits == 1].astype(int).values}), BT)
    nb = back.groupby('idx').size(); X['n_chm13_images_of_hs37d5_pos'] = 0
    X.loc[X.n_hits == 1, 'n_chm13_images_of_hs37d5_pos'] = nb.reindex(range(int((X.n_hits == 1).sum()))).fillna(0).astype(int).values
    same = [f'{oc}:{int(op)}:{r}:{a}' if isinstance(r, str) else None for oc, op, r, a in zip(X.o_chrom, X.o_pos.fillna(0), X.o_ref, X.o_alt)]
    swap = [f'{oc}:{int(op)}:{a}:{r}' if (st == 'other_has_alt' and isinstance(r, str)) else None
            for oc, op, r, a, st in zip(X.o_chrom, X.o_pos.fillna(0), X.o_ref, X.o_alt, X.state)]
    # for a flip, o_ref (= base on hs37d5) equals the called allele; the swapped record on hs37d5 is REF=o_ref... build explicitly
    snv = (X.ref.str.len() == 1) & (X.alt.str.len() == 1)
    cref = [V.revcomp(r) if sg == -1 else r for r, sg in zip(X.ref, X.sign.fillna(1))]
    calt = [V.revcomp(a) if sg == -1 else a for a, sg in zip(X.alt, X.sign.fillna(1))]
    swap = [f'{oc}:{int(op)}:{a}:{r}' if (st == 'other_has_alt' and s) else None
            for oc, op, r, a, st, s in zip(X.o_chrom, X.o_pos.fillna(0), cref, calt, X.state, snv)]
    X['hs37d5_key'] = [k if st in ('same_ref',) else None for k, st in zip(same, X.state)]
    X['hs37d5_key_swapped'] = swap
    cls, sub = [], []
    matched37 = set()
    for r in X.itertuples():
        k, ks = r.hs37d5_key, r.hs37d5_key_swapped
        if k and k in hi37:
            cls.append('shared'); sub.append('same_alleles'); matched37.add(k); continue
        if ks and ks in hi37:
            cls.append('shared'); sub.append('alleles_swapped_het_on_both'); matched37.add(ks); continue
        # what hs37d5 has at the image
        if r.n_hits != 1:
            what = 'no_image'
        elif k and k in hk.index:
            what = 'hs37d5_passes_in_1_library'
        elif k and k in anyrow37:
            what = 'hs37d5_called_fails_QC'
        elif ks and ks in hk.index:
            what = 'hs37d5_swapped_alleles_1_library'
        elif (r.o_chrom, int(r.o_pos)) in pos37:
            what = 'hs37d5_other_allele_at_position'
        else:
            what = 'not_called_on_hs37d5'
        if r.n_hits == 0 and r.absent_from_hs37d5:
            cls.append('absent_sequence')
        elif r.n_hits != 1:
            cls.append('not_liftable')
        elif r.state == 'other_has_alt':
            cls.append('reference_allele_flip')
        elif r.segdups or r.SD_T2T or r.hs37d5_segdup_at_image or r.n_chm13_images_of_hs37d5_pos > 1:
            cls.append('paralogue_segdup')
        else:
            cls.append('other')
        sub.append(what if r.state in ('same_ref', 'other_has_alt', 'not_liftable', 'multiple_images') else f'{what};{r.state}')
    X['class'] = cls; X['subclass'] = sub
    X = X.join(ann13[['SYMBOL', 'Consequence', 'IMPACT', 'ClinVar_CLNSIG', 'ClinVar_CLNREVSTAT', 'novel_vs_1KG']], on='key')
    X['known_1kg'] = 1 - X.novel_vs_1KG.fillna(1).astype(int)
    X['clin'] = X.ClinVar_CLNSIG.map(clin_class)
    X['direction'] = 'CHM13_high_tier_sites'
    # ------------------------------------------------------------ hs37d5 -> CHM13
    Hh = h[h.tier == 'high'].reset_index(drop=True)
    Y = V.cross_assembly_state(Hh, CL.lift(Hh, BT), V.FA['hs37d5'], V.FA['chm13'])
    Y = Y.join(a37[['known_1kg', 'stratum_segdups', 'stratum_lowmappability', 'stratum_cds', 'stratum_hs37d5_decoy_alignments',
                    'stratum_missing_or_multiple_in_GRCh38']], on='key', rsuffix='_ann')
    img = pd.DataFrame({'chrom': Y.o_chrom.fillna('NA'), 'pos': Y.o_pos.fillna(1).astype(int)})
    img = V.intersect_flags(img, {'sd13': f'{V.PACK}/chm13/strata/SD_T2T.bed', 'seg13': f'{V.PACK}/chm13/strata/segdups.bed'})
    Y['chm13_segdup_at_image'] = np.where(Y.n_hits == 1, ((img.sd13 + img.seg13) > 0).astype(int), 0)
    ck = c.set_index('key')
    yref = [V.revcomp(r) if sg == -1 else r for r, sg in zip(Y.ref, Y.sign.fillna(1))]
    yalt = [V.revcomp(a) if sg == -1 else a for a, sg in zip(Y.alt, Y.sign.fillna(1))]
    ysnv = (Y.ref.str.len() == 1) & (Y.alt.str.len() == 1)
    main = set([str(i) for i in range(1, 23)] + ['X', 'Y', 'MT'])
    cls, sub = [], []
    for r, rr, aa, s in zip(Y.itertuples(), yref, yalt, ysnv):
        if r.key in matched37:
            cls.append('shared'); sub.append('matched_by_CHM13_high_tier_site'); continue
        k = f'{r.o_chrom}:{int(r.o_pos)}:{r.o_ref}:{r.o_alt}' if (r.n_hits == 1 and isinstance(r.o_ref, str) and r.state == 'same_ref') else None
        ks = f'{r.o_chrom}:{int(r.o_pos)}:{aa}:{rr}' if (r.n_hits == 1 and r.state == 'other_has_alt' and s) else None
        if r.n_hits == 0:
            what = 'primary_chromosome' if r.chrom in main else ('decoy_hs37d5' if r.chrom == 'hs37d5' else 'unplaced_or_other_contig')
        elif r.n_hits > 1:
            what = 'multiple_CHM13_images'
        elif k and k in ck.index:
            what = 'chm13_passes_in_1_library' if ck.npass[k] == 1 else 'chm13_high_tier_allele_representation_differs'
        elif k and k in anyrow13:
            what = 'chm13_called_fails_QC'
        elif ks and ks in ck.index:
            what = 'chm13_swapped_alleles_1_library'
        else:
            what = 'not_called_on_chm13'
        if r.n_hits == 0:
            cls.append('absent_sequence')
        elif r.n_hits > 1:
            cls.append('paralogue_segdup')
        elif r.state == 'other_has_alt':
            cls.append('reference_allele_flip')
        elif r.stratum_segdups or r.chm13_segdup_at_image:
            cls.append('paralogue_segdup')
        else:
            cls.append('other')
        sub.append(what if r.state in ('same_ref', 'other_has_alt', 'not_liftable', 'multiple_images') else f'{what};{r.state}')
    Y['class'] = cls; Y['subclass'] = sub
    Y = Y.join(vep37[['SYMBOL', 'Consequence', 'IMPACT', 'ClinVar_CLNSIG', 'ClinVar_CLNREVSTAT']], on='key')
    Y['clin'] = Y.ClinVar_CLNSIG.map(clin_class)
    Y['direction'] = 'hs37d5_direct_high_tier_sites'
    Y['segdups'] = Y.stratum_segdups; Y['cds'] = Y.stratum_cds
    # ------------------------------------------------------------ summaries (long)
    def summarise(D, direction):
        for (cl, sb), g in list(D.groupby(['class', 'subclass'])) + [((cl, 'ALL'), g) for cl, g in D.groupby('class')] + [(('ALL', 'ALL'), D)]:
            snv_ = g[g.snv == 1]; tv = int((snv_.ts == 0).sum()); ge5 = g[g.npass >= 5]
            imp = g.IMPACT.fillna('none').value_counts(); cc = g.clin.value_counts()
            cons = g.Consequence.fillna('none').str.split(',').str[0].value_counts()
            d = {'n_sites': len(g), 'pct_of_direction_total': round(100 * len(g) / len(D), 3), 'n_snv': len(snv_), 'n_indel': len(g) - len(snv_),
                 'pct_known_1kg': round(100 * g.known_1kg.mean(), 2) if len(g) else np.nan,
                 'ts_tv_ratio': round(snv_.ts.sum() / tv, 3) if tv else np.nan,
                 'pct_damage_type_CtoT_GtoA_of_snv': round(100 * snv_.damage.mean(), 2) if len(snv_) else np.nan,
                 'pct_excess_het_of_sites_ge5_libraries': round(100 * ge5.exhet.mean(), 2) if len(ge5) else np.nan,
                 'pct_all_het': round(100 * (g.nhet == g.npass).mean(), 2) if len(g) else np.nan,
                 'pct_in_segdups_own_assembly': round(100 * g.segdups.mean(), 2) if len(g) else np.nan,
                 'pct_in_cds_own_assembly': round(100 * g.cds.mean(), 2) if len(g) else np.nan,
                 **{f'n_impact_{k}': int(imp.get(k, 0)) for k in ('HIGH', 'MODERATE', 'LOW', 'MODIFIER', 'none')},
                 **{f'n_clinvar_{k}': int(cc.get(k, 0)) for k in ('P_LP', 'conflicting', 'VUS', 'B_LB', 'other_clinvar', 'not_in_clinvar')},
                 **{f'n_consequence_{k}': int(v) for k, v in cons.head(8).items()}}
            for m, v in d.items():
                rows.append({'direction': direction, 'library_set': ls, 'class': cl, 'subclass': sb, 'metric': m, 'value': v})
    summarise(X, 'CHM13_high_tier_sites'); summarise(Y, 'hs37d5_direct_high_tier_sites')
    rows.append({'direction': 'lift', 'library_set': ls, 'class': 'ALL', 'subclass': 'ALL', 'metric': 'n_chm13_high_tier_sites', 'value': len(X)})
    rows.append({'direction': 'lift', 'library_set': ls, 'class': 'ALL', 'subclass': 'ALL', 'metric': 'n_hs37d5_direct_high_tier_sites', 'value': len(Y)})
    keep = ['direction', 'key', 'chrom', 'pos', 'ref', 'alt', 'npass', 'nhet', 'exhet', 'snv', 'damage', 'known_1kg', 'n_hits', 'o_chrom', 'o_pos',
            'sign', 'state', 'class', 'subclass', 'SYMBOL', 'Consequence', 'IMPACT', 'ClinVar_CLNSIG', 'ClinVar_CLNREVSTAT', 'segdups', 'cds']
    site_rows.append(pd.concat([X[keep], Y[keep]]).assign(library_set=ls))
for k, v in [('crossmap_sites_lifted_all26_pass_sites', cm_n)] + [(f'crossmap_{a}', b) for a, b in cm_fail.items()]:
    rows.append({'direction': 'lift', 'library_set': 'all26', 'class': 'ALL', 'subclass': 'ALL', 'metric': k, 'value': v})
pd.DataFrame(rows).to_csv(f'{out}/var_chm13_vs_hs37d5_classes.tsv', sep='\t', index=False)
pd.concat(site_rows).rename(columns={'npass': 'n_passing_libraries', 'nhet': 'n_het_libraries'}).to_csv(f'{out}/var_chm13_vs_hs37d5_sites.tsv.gz', sep='\t', index=False)
os.remove(vv)
print('part C done')
