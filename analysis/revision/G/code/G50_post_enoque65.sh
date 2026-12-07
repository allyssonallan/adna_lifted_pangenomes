#!/usr/bin/env bash
# Recompute every per-library metric of T01-T04 (and T25) for the re-mapped Enoque65 with the repository's own scripts
# (copied unmodified from commit 2220436 into G/root/scripts, so ROOT = G/root: full/bams = new BAMs).
set -euo pipefail
G=/home/test1/adna_clinical/revision_tracks/G; L=/home/test1/adna_clinical/leviosam2_experiments
W=/home/test1/adna_clinical/revision_tracks/_inputs/ws/c765f68b-59ba-40db-a680-f44dc7ab43f0/leviosam2_adna
LEV=/home/test1/.claude-science/conda/envs/leviosam/bin; QCE=/home/test1/.claude-science/conda/envs/adnaqc/bin
S=Enoque65; cd $G/root
# chains/: after the lifts, give 10_full_compare.py the new-sequence BEDs too (chains_full lacks the chain-gap BEDs)
if [ -L chains ]; then rm chains; mkdir chains; for f in $L/chains_full/* $L/chains/*; do ln -sfn $f chains/$(basename $f); done; fi
# --- T02 / T04 / T25 inputs: 10_full_compare.py (yield, newseq, subsample metrics incl. damage)
mkdir -p results/full
[ -s results/full/$S/paired.tsv ] || PATH=$LEV:$PATH $LEV/python scripts/10_full_compare.py $S full results/full/$S 25
F=$G/work/full_new; mkdir -p $F
for d in $L/results/full/*/; do n=$(basename $d); [ $n = $S ] || ln -sfn $d $F/$n; done; ln -sfn $G/root/results/full/$S $F/$S
$LEV/python scripts/15_pool_compare.py $F > $G/logs/G50_pool_new.log
# --- T01: aDNA QC chain on the new CN1 BAM
Q=$G/root/results/adna_qc; mkdir -p $Q
[ -s $Q/$S/$S.qc_done.tsv ] || PATH=$QCE:$PATH bash scripts/16_adna_qc.sh $S $Q 16 > $Q/$S.run.log 2>&1
PATH=$QCE:$PATH bash scripts/16b_damage_fixup.sh $S $Q > $Q/$S/fixup.log 2>&1
PATH=$QCE:$PATH $QCE/python scripts/17_mt_contamination.py $Q $Q/mt_contamination_Enoque65.tsv 10 > $Q/mt_contamination.log 2>&1
# chrX contamination (commands as in the original xcontam/*.arg and log; not scripted in the repository)
mkdir -p $Q/xcontam
$QCE/angsd -i full/bams/$S/$S.hs37d5.bam -r X:5000000-154900000 -doCounts 1 -iCounts 1 -minMapQ 30 -minQ 20 -remove_bads 1 -uniqueOnly 1 -out $Q/xcontam/$S > $Q/xcontam/$S.angsd.log 2>&1
(cd $Q && $QCE/contamination -a xcontam/$S.icnts.gz -h $W/annot/angsd/HapMapChrX.gz -b 5000000 -c 154900000 -d 3 -e 20 -p 4 -s 1 > xcontam/$S.contam.txt 2>&1)
# sex: chrX / chrY read density vs autosomes from idxstats of the deduplicated CN1 MAPQ>=25 BAM (rule M >= 0.03, F <= 0.003)
$LEV/python - <<PY
import re, pandas as pd
Q='$Q'; S='$S'
t=pd.read_csv(f'{Q}/{S}/{S}.idxstats.tsv',sep='\t',header=None,names=['c','l','m','u'])
a=t[t.c.isin([f'chr{i}' for i in range(1,23)])]; d=a.m.sum()/a.l.sum()
rx=t[t.c=='chrX'].iloc[0]; ry=t[t.c=='chrY'].iloc[0]; rx=rx.m/rx.l/d; ry=ry.m/ry.l/d
sex='M' if ry>=0.03 else ('F' if ry<=0.003 else 'ambiguous')
txt=open(f'{Q}/xcontam/{S}.contam.txt').read()
n=int(re.search(r'nSNP sites: (\d+)',txt).group(1))
m=re.search(r'Method1: new_llh Version: MoM:(\S+) SE\(MoM\):(\S+) ML:(\S+) SE\(ML\):(\S+)',txt)
x=pd.read_csv('$W/results/adna_qc/xchr_contamination.tsv',sep='\t')
x.loc[x['sample']==S,['x_ratio','y_ratio','sex','n_snp_sites','MoM','SE_MoM','ML','SE_ML']]=[round(rx,4),round(ry,4),sex,float(n),float(m.group(1)),float(m.group(2)),float(m.group(3)),float(m.group(4))]
x.to_csv('$G/work/xchr_contamination_new.tsv',sep='\t',index=False)
mt=pd.read_csv('$W/results/adna_qc/mt_contamination.tsv',sep='\t'); mn=pd.read_csv(f'{Q}/mt_contamination_Enoque65.tsv',sep='\t')
mt=pd.concat([mt[mt['sample']!=S],mn[mn['sample']==S]]).sort_values('sample'); mt.to_csv('$G/work/mt_contamination_new.tsv',sep='\t',index=False)
print('sex',S,round(rx,4),round(ry,4),sex,'xcontam',n,m.groups())
PY
QN=$G/work/qc_new; rm -rf $QN; mkdir -p $QN
for d in $W/results/adna_qc/*/; do n=$(basename $d); [ $n = xcontam ] || [ $n = $S ] || ln -sfn $d $QN/$n; done; ln -sfn $Q/$S $QN/$S
cp $G/work/xchr_contamination_new.tsv $QN/xchr_contamination.tsv; cp $G/work/mt_contamination_new.tsv $QN/mt_contamination.tsv
$LEV/python scripts/19_qc_summary.py $QN > $G/logs/G50_qc_summary_new.log
# --- T03: per-read arrays of the four direct arms (clip-aware extractor, validated identical to extract.py) + join_div.py
$LEV/python $G/scripts/G21_drive_extract.py $G/root/full/bams $G/work/arr_new 24 $S > $G/logs/G50_extract_new.log 2>&1
mkdir -p $G/work/review_new; ln -sfn $G/work/arr_new $G/work/review_new/arr
REVIEW_OUT=$G/work/review_new $LEV/python /home/test1/adna_clinical/adna_lifted_pangenomes/analysis/review_checks/code/join_div.py $S
$LEV/python $G/scripts/G22_join_clip.py $G/work/arr_new $S $G/work/clipdiv_Enoque65_l1024.tsv
echo POST_DONE
