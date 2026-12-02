import gzip, os, subprocess, re
A=__import__('os').environ.get('LEVIOSAM2_ADNA_ROOT', '.')
DL='regions/dl'; OUT='regions/pack'
FAI={'hs37d5':f'{A}/refs/hs37d5/hs37d5.fa.fai','grch38':f'{A}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai',
     'chm13':f'{A}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa.fai','cn1':f'{A}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa.fai'}
manifest=[]
def sh(c): subprocess.run(c,shell=True,check=True,executable='/bin/bash')
def genome(b):
    g=f'{OUT}/{b}/genome.txt'; os.makedirs(f'{OUT}/{b}/strata',exist_ok=True)
    sh(f"cut -f1,2 {FAI[b]} > {g}"); return g
def contigs(b): return set(l.split('\t')[0] for l in open(FAI[b]))
def finish(b,name,tmp,source,merge=True,sub='strata'):
    g=f'{OUT}/{b}/genome.txt'; out=f'{OUT}/{b}/{sub}/{name}.bed' if sub else f'{OUT}/{b}/{name}.bed'
    os.makedirs(os.path.dirname(out),exist_ok=True)
    keep=contigs(b)
    with open(tmp) as f, open(tmp+'.f','w') as o:
        for l in f:
            if l.startswith(('#','track','browser')): continue
            p=l.rstrip('\n').split('\t')
            if len(p)>=3 and p[0] in keep and int(p[2])>int(p[1]): o.write('\t'.join(p)+'\n')
    m="| bedtools merge -i -" if merge else ""
    sh(f"bedtools sort -g {g} -i {tmp}.f {m} > {out}")
    n=sum(1 for _ in open(out)); bp=sum(int(l.split('\t')[2])-int(l.split('\t')[1]) for l in open(out))
    manifest.append((b,sub or '.',name,os.path.relpath(out,OUT),n,bp,source)); os.remove(tmp); os.remove(tmp+'.f'); return out
GI={'hs37d5':'GRCh37','grch38':'GRCh38','chm13':'CHM13'}
STR={'alldifficult':'Union/{g}_alldifficultregions','notdifficult':'Union/{g}_notinalldifficultregions',
 'lowmap_or_segdup':'Union/{g}_alllowmapandsegdupregions','segdups':'SegmentalDuplications/{g}_segdups',
 'lowmappability':'Mappability/{g}_lowmappabilityall','tandemrepeats_homopolymers':'LowComplexity/{g}_AllTandemRepeatsandHomopolymers_slop5',
 'gc_lt25_or_gt65':'GCcontent/{g}_gclt25orgt65_slop50','MHC':'OtherDifficult/{g}_MHC','KIR':'OtherDifficult/{g}_KIR','VDJ':'OtherDifficult/{g}_VDJ',
 'refseq_cds':'Functional/{g}_refseq_cds','chrX_PAR':'XY/{g}_chrX_PAR',
 'CMRG_falselyduplicatedgenes':'FunctionalTechnicallyDifficult/{g}_CMRGv1.00_falselyduplicatedgenes','CMRG_KMT2C_duplication':'FunctionalTechnicallyDifficult/{g}_CMRGv1.00_duplicationinKMT2C',
 'false_dup_correct_copy':'OtherDifficult/{g}_false_duplications_correct_copy','false_dup_incorrect_copy':'OtherDifficult/{g}_false_duplications_incorrect_copy',
 'collapsed_dup_FP':'OtherDifficult/{g}_collapsed_duplication_FP_regions','hs37d5_decoy_alignments':'OtherDifficult/{g}_hs37d5_decoy_alignments',
 'missing_or_multiple_in_GRCh38':'OtherDifficult/{g}_missing_and_multiple_alignments_of_GRCh38','rDNA':'OtherDifficult/{g}_rDNA','telomeres':'Telomere/{g}_telomeres'}
for b,g in GI.items():
    genome(b)
    for name,pat in STR.items():
        src=f"{DL}/{g}@all/{pat.format(g=g)}.bed.gz"
        if not os.path.exists(src): continue
        tmp=f'{OUT}/{b}/tmp.bed'
        with gzip.open(src,'rt') as f, open(tmp,'w') as o:
            for l in f:
                if l.startswith(('#','track')): continue
                o.write('\t'.join(l.rstrip('\n').split('\t')[:3])+'\n')
        finish(b,name,tmp,f"GIAB stratifications v3.6 {pat.format(g=g)}.bed.gz")
genome('cn1')
def gencode(b,gtf,strip):
    cds=open(f'{OUT}/{b}/tmpc.bed','w'); gen=open(f'{OUT}/{b}/tmpg.bed','w')
    with gzip.open(gtf,'rt') as f:
        for l in f:
            if l[0]=='#': continue
            p=l.split('\t')
            if p[2] not in('gene','CDS'): continue
            c=p[0]
            if strip: c='MT' if c=='chrM' else c[3:]
            gn=re.search('gene_name "([^"]+)"',p[8]).group(1); gt=re.search('gene_type "([^"]+)"',p[8]).group(1)
            if p[2]=='gene': gen.write(f"{c}\t{int(p[3])-1}\t{p[4]}\t{gn}|{gt}\n")
            else: cds.write(f"{c}\t{int(p[3])-1}\t{p[4]}\t{gn}\n")
    cds.close(); gen.close()
    src=os.path.basename(gtf)
    sh(f"cp {OUT}/{b}/tmpc.bed {OUT}/{b}/tmpc2.bed")
    finish(b,'cds_named',f'{OUT}/{b}/tmpc.bed',src+' CDS (gene name col 4)',merge=False,sub='')
    finish(b,'cds',f'{OUT}/{b}/tmpc2.bed',src+' CDS merged')
    finish(b,'genes',f'{OUT}/{b}/tmpg.bed',src+' gene spans (name|type)',merge=False,sub='')
gencode('hs37d5',f'{DL}/gencode.v35lift37.annotation.gtf.gz',True)
gencode('grch38',f'{DL}/gencode.v35.annotation.gtf.gz',False)
for b in('chm13','cn1'):
    t=f'{OUT}/{b}/tmpc.bed'
    with open(f'{A}/annot/{b}/exons.bed') as f, open(t,'w') as o:
        for l in f:
            p=l.rstrip('\n').split('\t')
            if len(p)<4: continue
            nm,ty=p[3].rsplit('|',1) if '|' in p[3] else (p[3],'CDS')
            if ty=='CDS': o.write(f"{p[0]}\t{p[1]}\t{p[2]}\t{nm}\n")
    sh(f"cp {t} {OUT}/{b}/tmpc2.bed")
    srcd={'chm13':'annot/chm13/exons.bed (GENCODEv35 CAT/Liftoff CDS)','cn1':'annot/cn1/exons.bed (CN1v1.0.1 GRCh38-projected Liftoff GFF CDS)'}[b]
    finish(b,'cds_named',t,srcd,merge=False,sub=''); finish(b,'cds',f'{OUT}/{b}/tmpc2.bed',srcd+' merged')
    sh(f"cp {A}/annot/{b}/genes.bed {OUT}/{b}/tmpg.bed"); finish(b,'genes',f'{OUT}/{b}/tmpg.bed',f'annot/{b}/genes.bed (name|type)',merge=False,sub='')
cm={}
for b,g in(('hs37d5','GRCh37'),('grch38','GRCh38')):
    t=f'{OUT}/{b}/tmp.bed'; sh(f"cut -f1-4 {DL}/{g}_CMRG_benchmark_gene_coordinates.bed > {t}")
    cm[b]=[l.split('\t')[3].strip() for l in open(t)]
    finish(b,'cmrg_genes',t,f'GIAB CMRG v1.00 {g}_CMRG_benchmark_gene_coordinates.bed',merge=False,sub='')
    t=f'{OUT}/{b}/tmp.bed'; sh(f"cut -f1-3 {DL}/HG002_{g}_CMRG_smallvar_v1.00.bed > {t}")
    finish(b,'CMRG_smallvar_benchmark_regions',t,f'GIAB CMRG v1.00 HG002_{g}_CMRG_smallvar_v1.00.bed')
names=set(cm['hs37d5'])|set(cm['grch38'])
for b in('chm13','cn1'):
    t=f'{OUT}/{b}/tmp.bed'; found=set()
    with open(f'{OUT}/{b}/genes.bed') as f, open(t,'w') as o:
        for l in f:
            p=l.rstrip('\n').split('\t'); nm=p[3].split('|')[0]
            if nm in names: o.write(f"{p[0]}\t{p[1]}\t{p[2]}\t{nm}\n"); found.add(nm)
    finish(b,'cmrg_genes',t,f'CMRG v1.00 gene names matched in {b} gene annotation ({len(found)}/{len(names)} found; repeated names = extra copies)',merge=False,sub='')
    open(f'{OUT}/{b}/cmrg_genes_not_found.txt','w').write('\n'.join(sorted(names-found))+'\n')
t=f'{OUT}/chm13/tmp.bed'; sh(f"grep -v '^track' {A}/annot/chm13/chm13v2.0_SD.bed | cut -f1-3 > {t}"); finish('chm13','SD_T2T',t,'chm13v2.0_SD.bed')
t=f'{OUT}/chm13/tmp.bed'; sh(f"grep -v '^track' {A}/annot/chm13/chm13v2.0_censat_v2.1.bed | cut -f1-3 > {t}"); finish('chm13','censat',t,'chm13v2.0_censat_v2.1.bed')
t=f'{OUT}/chm13/tmp.bed'; sh(f"zcat {A}/annot/chm13/hs1_nonSyntenic.txt.gz | cut -f2-4 > {t}"); finish('chm13','nonsyntenic_vs_hg38',t,'UCSC hs1 nonSyntenic (chm13v2 unique to hg38)')
for b,ch in(('hs37d5','chm13v2-hs37d5'),('grch38','chm13v2-grch38')):
    t=f'{OUT}/chm13/tmp.bed'; sh(f"cut -f1-3 {A}/chains/{ch}.commit_source.bed > {t}"); finish('chm13',f'absent_from_{b}',t,f'chains/{ch}.commit_source.bed (CHM13 sequence with no {b} counterpart, blocks >=5 kb)')
for b,ch in(('hs37d5','cn1-hs37d5.selfbuilt'),('grch38','cn1-grch38.selfbuilt'),('chm13','cn1-chm13.selfbuilt')):
    t=f'{OUT}/cn1/tmp.bed'; sh(f"cut -f1-3 {A}/chains/{ch}.commit_source.bed > {t}"); finish('cn1',f'absent_from_{b}',t,f'chains/{ch}.commit_source.bed')
t=f'{OUT}/chm13/tmp.bed'; sh(f"cut -f1-3 {A}/chains/chm13-cn1.targetgaps.bed > {t}"); finish('chm13','absent_from_cn1',t,'chains/chm13-cn1.targetgaps.bed')
ms,me=[int(x) for x in open(f'{OUT}/chm13/strata/MHC.bed').read().split('\t')[1:3]]
lo=[];hi=[]
for l in open(f'{A}/refs/cn1/selfchain_CN1v1.0.1_to_chm13.asm5.paf'):
    p=l.split('\t')
    if p[0]!='chr6' or p[5]!='chr6' or 'tp:A:P' not in l or p[4]!='+': continue
    qs,qe,ts,te=int(p[2]),int(p[3]),int(p[7]),int(p[8])
    if te<=ms or ts>=me or (te-ts)<50000: continue
    f=lambda x: qs+int((min(max(x,ts),te)-ts)*(qe-qs)/(te-ts))
    lo.append(f(ms)); hi.append(f(me))
t=f'{OUT}/cn1/tmp.bed'; open(t,'w').write(f"chr6\t{min(lo)}\t{max(hi)}\n")
finish('cn1','MHC',t,f'CHM13 GIAB MHC interval projected through CN1->CHM13 minimap2 asm5 primary alignments ({len(lo)} blocks; boundaries interpolated, approximate)')
for n in('clinvar_plp2star_sites.b37','clinvar_plp2star_gene_spans.b37'):
    t=f'{OUT}/hs37d5/tmp.bed'; sh(f"cp {A}/annot/{n}.bed {t}"); finish('hs37d5',n.replace('.b37',''),t,f'annot/{n}.bed (project ClinVar 2-star P/LP panel, GRCh37)',merge=False,sub='')
for b in('hs37d5','grch38','chm13','cn1'):
    for s in sorted(os.listdir(f'{OUT}/{b}/strata')):
        nm=s[:-4]
        if nm in('cds','refseq_cds'): continue
        t=f'{OUT}/{b}/tmp.bed'; sh(f"bedtools intersect -a {OUT}/{b}/strata/cds.bed -b {OUT}/{b}/strata/{s} > {t}")
        finish(b,f'cds_x_{nm}',t,f'cds ∩ {nm}',sub='strata_cds')
with open(f'{OUT}/MANIFEST.tsv','w') as o:
    o.write('build\tgroup\tname\tpath\tn_intervals\tbp\tsource\n')
    for r in manifest: o.write('\t'.join(map(str,r))+'\n')
