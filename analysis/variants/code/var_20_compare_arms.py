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
if build == 'hs37d5':
    beds['clinvar_plp2star_panel_site'] = f'{V.PACK}/hs37d5/clinvar_plp2star_sites.bed'
U = V.intersect_flags(U, beds)
STR = list(beds)
ann = U.set_index('key')
for k in S:
    S[k] = S[k].join(ann[['known_1kg'] + STR], on='key')

# ---------------------------------------------------------------- 1. per-arm summaries
rows = []
def emit(table, base, d):
    for m, v in d.items():
        table.append({**base, 'metric': m, 'value': v})
for (a, ls), s in S.items():
    for tier, sub in (('high', s[s.tier == 'high']), ('single', s[s.tier == 'single']), ('all', s)):
        emit(rows, {'build': build, 'arm': a, 'library_set': ls, 'tier': tier}, V.proxies(sub, STR))
pd.DataFrame(rows).to_csv(f'{out}/{build}.arm_site_summary.tsv', sep='\t', index=False)

# ---------------------------------------------------------------- 2. pairwise + three-way, 3. private proxies, fate
pw, pp, fate = [], [], []
def gt_pass(a, libs):
    p = G[a][(G[a]['pass'] == 1) & G[a]['sample'].isin(libs)]
    return p.set_index(['key', 'sample'])['gt'].astype(str)
for ls, libs in LSETS.items():
    GP = {a: gt_pass(a, libs) for a in arms}
    for tier in ('high', 'all'):
        sets = {a: (set(S[(a, ls)].key[S[(a, ls)].tier == 'high']) if tier == 'high' else set(S[(a, ls)].key)) for a in arms}
        tab = {a: S[(a, ls)].set_index('key') for a in arms}
        for a, b in ((direct, l13), (direct, lcn), (l13, lcn)):
            A, B = sets[a], sets[b]; sh_, pa, pb = A & B, A - B, B - A
            base = {'build': build, 'library_set': ls, 'tier': tier, 'arm_a': a, 'arm_b': b}
            # genotype concordance where the same library passes QC in both arms at a shared site
            ia = GP[a][GP[a].index.get_level_values(0).isin(sh_)]; ib = GP[b][GP[b].index.get_level_values(0).isin(sh_)]
            j = pd.concat([ia.rename('a'), ib.rename('b')], axis=1, join='outer')
            both = j.dropna(); conc = int((both.a == both.b).sum())
            emit(pw, base, {'n_sites_a': len(A), 'n_sites_b': len(B), 'n_shared': len(sh_), 'n_private_a': len(pa),
                            'n_private_b': len(pb), 'jaccard': round(len(sh_) / max(1, len(A | B)), 5),
                            'pct_of_a_shared': round(100 * len(sh_) / max(1, len(A)), 3),
                            'pct_of_b_shared': round(100 * len(sh_) / max(1, len(B)), 3),
                            'n_genotypes_passing_in_both_at_shared_sites': len(both), 'n_genotypes_concordant': conc,
                            'pct_genotype_concordance': round(100 * conc / max(1, len(both)), 4),
                            'n_genotypes_passing_only_in_a_at_shared_sites': int(j.b.isna().sum()),
                            'n_genotypes_passing_only_in_b_at_shared_sites': int(j.a.isna().sum()),
                            'n_discordant_het_in_a_hom_in_b': int(((both.a != both.b) & both.a.isin(['0/1', '1/0'])).sum()),
                            'n_discordant_hom_in_a_het_in_b': int(((both.a != both.b) & both.b.isin(['0/1', '1/0'])).sum())})
            cmp_ = f'{short[a]}_vs_{short[b]}'
            for name, keys, src in (('shared_metrics_from_a', sh_, a), ('shared_metrics_from_b', sh_, b),
                                    ('private_a', pa, a), ('private_b', pb, b)):
                sub = tab[src].loc[sorted(keys)] if keys else tab[src].iloc[0:0]
                emit(pp, {'build': build, 'library_set': ls, 'tier': tier, 'comparison': cmp_, 'site_set': name,
                          'metrics_from_arm': src}, V.proxies(sub.reset_index(), STR))
            # fate of private sites in the other arm (genotype-table evidence)
            for name, keys, src, oth in (('private_a', pa, a, b), ('private_b', pb, b, a)):
                go = G[oth][G[oth].key.isin(keys) & G[oth]['sample'].isin(libs)]
                npass_o = go[go['pass'] == 1].groupby('key').size()
                nrow_o = go.groupby('key').size()
                # dominant reason among failing genotypes of the other arm
                fr = go[go['pass'] == 0].assign(fr=lambda d: d.fail_reasons.astype(str))
                top = fr.groupby('key').fr.agg(lambda x: collections.Counter(r for v in x for r in v.split(',')).most_common(1)[0][0])
                for k in keys:
                    npo = int(npass_o.get(k, 0)); nro = int(nrow_o.get(k, 0))
                    st = ('passes_in_other_arm_other_tier' if npo >= 1 else
                          'called_but_fails_QC_in_other_arm' if nro >= 1 else 'no_nonref_genotype_in_other_arm')
                    fate.append((build, ls, tier, cmp_, name, src, oth, k, st, npo, nro, top.get(k, '') if npo == 0 else ''))
        # three-way split
        A, B, C = sets[direct], sets[l13], sets[lcn]
        regions = {'in_all_three': A & B & C, 'direct_only': A - B - C, 'from_chm13_only': B - A - C,
                   'from_cn1_only': C - A - B, 'direct_and_from_chm13_not_cn1': (A & B) - C,
                   'direct_and_from_cn1_not_chm13': (A & C) - B, 'both_lifted_not_direct': (B & C) - A}
        for name, keys in regions.items():
            src = direct if name in ('in_all_three', 'direct_only', 'direct_and_from_chm13_not_cn1', 'direct_and_from_cn1_not_chm13') else (l13 if 'chm13' in name or name == 'both_lifted_not_direct' else lcn)
            sub = tab[src].loc[sorted(keys)] if keys else tab[src].iloc[0:0]
            emit(pp, {'build': build, 'library_set': ls, 'tier': tier, 'comparison': 'three_way', 'site_set': name,
                      'metrics_from_arm': src}, V.proxies(sub.reset_index(), STR))
            pw.append({'build': build, 'library_set': ls, 'tier': tier, 'arm_a': 'three_way', 'arm_b': 'three_way',
                       'metric': f'n_{name}', 'value': len(keys)})
pd.DataFrame(pw).to_csv(f'{out}/{build}.arm_pairwise.tsv', sep='\t', index=False)
pd.DataFrame(pp).to_csv(f'{out}/{build}.private_site_proxies.tsv', sep='\t', index=False)
F = pd.DataFrame(fate, columns=['build', 'library_set', 'tier', 'comparison', 'site_set', 'arm', 'other_arm', 'key',
                                'status_in_other_arm', 'n_passing_libraries_other_arm', 'n_nonref_genotypes_other_arm',
                                'dominant_fail_reason_other_arm'])
F = F.join(ann[['known_1kg'] + STR], on='key')
F.to_csv(f'{out}/{build}.private_site_fate.sites.tsv.gz', sep='\t', index=False)
fs = F.groupby(['build', 'library_set', 'tier', 'comparison', 'site_set', 'arm', 'other_arm', 'status_in_other_arm',
                'dominant_fail_reason_other_arm']).agg(n_sites=('key', 'size'), pct_known_1kg=('known_1kg', lambda x: round(100 * x.mean(), 2)),
                                                       pct_in_segdups=('stratum_segdups', lambda x: round(100 * x.mean(), 2)),
                                                       pct_in_lowmap_or_segdup=('stratum_lowmap_or_segdup', lambda x: round(100 * x.mean(), 2))).reset_index()
fs.to_csv(f'{out}/{build}.private_site_fate.tsv', sep='\t', index=False)

# ---------------------------------------------------------------- 4. per-library metrics + paired statistics
lib_rows = []
for a in arms:
    md = pd.read_csv(f'{V.WS}/vc/{a}/{a}.median_depth.tsv', sep='\t').set_index('library')
    hi24 = set(S[(a, 'primary24')].key[S[(a, 'primary24')].tier == 'high'])
    p = G[a][G[a]['pass'] == 1].join(ann[['known_1kg', 'stratum_alldifficult', 'stratum_segdups']], on='key')
    p = p.assign(snv=(p.ref.str.len() == 1) & (p.alt.str.len() == 1), ra=p.ref + p.alt)
    p['ts'] = p.snv & p.ra.isin(['AG', 'GA', 'CT', 'TC']); p['dmg'] = p.snv & p.ra.isin(['CT', 'GA']); p['hi'] = p.key.isin(hi24)
    allg = G[a].groupby('sample', observed=False).size()
    for lib, g in p.groupby('sample', observed=False):
        snv = g[g.snv]; tv = int((~snv.ts).sum()); h = g[g.hi]; hs = h[h.snv]; htv = int((~hs.ts).sum())
        pct = lambda x, n: round(100 * x / n, 4) if n else np.nan
        lib_rows.append({'build': build, 'arm': a, 'library': lib, 'library_set': 'primary' if lib in V.PRIMARY else 'sensitivity_Brazil',
                         'sex_call': md.sex_call.get(lib), 'median_depth_at_covered_called_sites': md.median_depth_at_covered_called_sites.get(lib),
                         'n_nonref_genotypes_before_QC': int(allg.get(lib, 0)), 'n_genotypes_passing_QC': len(g),
                         'n_passing_at_high_tier_sites': len(h), 'pct_passing_known_1kg': pct(g.known_1kg.sum(), len(g)),
                         'pct_passing_known_1kg_high_tier': pct(h.known_1kg.sum(), len(h)),
                         'ts_tv_passing': round(snv.ts.sum() / tv, 4) if tv else np.nan,
                         'ts_tv_passing_high_tier': round(hs.ts.sum() / htv, 4) if htv else np.nan,
                         'pct_damage_type_of_passing_snv': pct(snv.dmg.sum(), len(snv)),
                         'pct_damage_type_of_passing_snv_high_tier': pct(hs.dmg.sum(), len(hs)),
                         'pct_het_of_passing': pct(g.het.sum(), len(g)),
                         'pct_passing_in_alldifficult': pct(g.stratum_alldifficult.sum(), len(g)),
                         'pct_passing_in_segdups': pct(g.stratum_segdups.sum(), len(g))})
L = pd.DataFrame(lib_rows)
L.to_csv(f'{out}/{build}.library_arm_metrics.tsv', sep='\t', index=False)
mets = [c for c in L.columns if c.startswith(('n_', 'pct_', 'ts_tv', 'median_depth'))]
ps = []
for subset, sel in (('primary24', L.library_set == 'primary'), ('sensitivity_Brazil_n2', L.library_set != 'primary')):
    W = {m: L[sel].pivot(index='library', columns='arm', values=m) for m in mets}
    for m in mets:
        for a, b in ((direct, l13), (direct, lcn), (l13, lcn)):
            d = (W[m][b] - W[m][a]).astype(float); st = V.hl_ci(d.values)
            ps.append({'build': build, 'library_subset': subset, 'metric': m, 'arm_reference': a, 'arm_test': b,
                       'n_libraries': st['n'], 'median_reference': float(W[m][a].median()), 'median_test': float(W[m][b].median()),
                       'median_paired_difference_test_minus_reference': st['median'], 'hodges_lehmann_difference': st['hl'],
                       'ci95_low': st['lo'], 'ci95_high': st['hi'], 'wilcoxon_signed_rank_p': st['p'] if subset == 'primary24' else np.nan,
                       'n_libraries_test_gt_reference': int((d > 0).sum()), 'n_libraries_test_lt_reference': int((d < 0).sum())})
pd.DataFrame(ps).to_csv(f'{out}/{build}.library_paired_stats.tsv', sep='\t', index=False)

# ---------------------------------------------------------------- 5. site tables / sites-only VCFs
allsites = []
for a in arms:
    s24 = S[(a, 'primary24')].set_index('key'); s26 = S[(a, 'all26')].set_index('key')
    t = s26[['chrom', 'pos', 'ref', 'alt', 'npass', 'nhet', 'exhet', 'snv', 'ts', 'damage', 'known_1kg'] + STR].rename(
        columns={'npass': 'npass_all26', 'nhet': 'nhet_all26', 'exhet': 'exhet_all26'})
    t['npass_primary24'] = s24.npass.reindex(t.index).fillna(0).astype(int); t['nhet_primary24'] = s24.nhet.reindex(t.index).fillna(0).astype(int)
    t['exhet_primary24'] = s24.exhet.reindex(t.index).fillna(0).astype(int)
    t['tier_primary24'] = np.where(t.npass_primary24 >= 2, 'high', np.where(t.npass_primary24 == 1, 'single', 'sensitivity_libraries_only'))
    t['tier_all26'] = np.where(t.npass_all26 >= 2, 'high', 'single')
    t.insert(0, 'arm', a); allsites.append(t.reset_index())
    order = {l.split()[0]: i for i, l in enumerate(open(V.FA[build] + '.fai'))}
    tt = t.assign(o=t.chrom.map(order)).sort_values(['o', 'pos'])
    p = f'{out}/sites_{a}.vcf'
    with open(p, 'w') as f:
        f.write('##fileformat=VCFv4.2\n##source=var_12_call_arms.py+var_20_compare_arms.py (sites only; no genotypes)\n')
        for l in open(V.FA[build] + '.fai'):
            f.write(f'##contig=<ID={l.split()[0]},length={l.split()[1]}>\n')
        for k, d in (('NPASS24', 'Libraries (24 primary) with a QC-passing non-reference genotype'), ('NHET24', 'Heterozygous among NPASS24'),
                     ('NPASS26', 'Same, all 26 libraries (adds Brazil2/Brazil12 sensitivity libraries)'), ('NHET26', 'Heterozygous among NPASS26')):
            f.write(f'##INFO=<ID={k},Number=1,Type=Integer,Description="{d}">\n')
        f.write('##INFO=<ID=TIER24,Number=1,Type=String,Description="high (>=2 primary libraries), single, or sensitivity_libraries_only">\n')
        for k, d in (('EXHET24', '>=5 passing primary libraries and >=80% heterozygous'), ('DAMAGE', 'C>T or G>A SNV'), ('KNOWN1KG', 'allele present in 1000 Genomes'),
                     ('SEGDUP', 'GIAB v3.6 segdups stratum'), ('LOWMAP', 'GIAB v3.6 lowmappabilityall stratum'), ('CDS', 'GENCODE v35 CDS')):
            f.write(f'##INFO=<ID={k},Number=0,Type=Flag,Description="{d}">\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for r in tt.itertuples():
            info = [f'NPASS24={r.npass_primary24}', f'NHET24={r.nhet_primary24}', f'NPASS26={r.npass_all26}', f'NHET26={r.nhet_all26}', f'TIER24={r.tier_primary24}']
            info += [n for n, v in (('EXHET24', r.exhet_primary24), ('DAMAGE', r.damage), ('KNOWN1KG', r.known_1kg), ('SEGDUP', r.stratum_segdups),
                                    ('LOWMAP', r.stratum_lowmappability), ('CDS', r.stratum_cds)) if v]
            f.write(f'{r.chrom}\t{r.pos}\t.\t{r.ref}\t{r.alt}\t.\tPASS\t{";".join(info)}\n')
    V.sh(f'bgzip -f {p} && tabix -f -p vcf {p}.gz')
pd.concat(allsites).to_csv(f'{out}/{build}.sites_annotated.tsv.gz', sep='\t', index=False)
os.remove(vcf)
print(build, 'done;', {short[a]: (len(S[(a, 'primary24')]), int((S[(a, 'primary24')].tier == 'high').sum())) for a in arms})
