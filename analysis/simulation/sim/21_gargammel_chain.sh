#!/usr/bin/env bash
# gargammel chain for S1 (one job = one slice of the fragments; run K jobs in parallel with different seeds):
#   fragSim (personalised diploid genome / exome windows; empirical length frequencies, -f)
#   -> [deamSim -mapdamage <misincorporation.txt> double]   (skipped for the no-damage control)
#   -> adptSim (single-end, read length 125, TruSeq adapter with a 6-nt index so that AdapterRemoval's default adapter matches)
#   -> ART art_illumina (HiSeq 2500 profile HS25, amplicon mode = one read per fragment, 125 bp)
#   -> AdapterRemoval with the project settings (--trimns --trimqualities --minquality 20 --minlength 30)
# The 'none' and 'damaged' branches start from the SAME fragSim fragments (paired design); ART errors are drawn separately.
# Usage: 21_gargammel_chain.sh <profile: user|untreated> <job index> <n_gw> <n_exome> <diploid.fa> <windows.fa> <len_freq.tsv>
#                              <misincorporation.txt> <outdir> <seed>
set -euo pipefail
PROF=$1; J=$2; NGW=$3; NEX=$4; DIP=$5; WIN=$6; LEN=$7; MIS=$8; O=$9; SEED=${10}
G=${CONDA_ENVS_DIR:?set CONDA_ENVS_DIR (see config/config.env)}/gargammel/bin
AD=AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG
P=$O/$PROF.j$J; mkdir -p $O
$G/fragSim -n $NGW -f $LEN --seed $((SEED+J)) -tmp $O $DIP 2> $P.fragSim_gw.log | awk -v j=$J 'NR%2==1{n++; print substr($0,2) > "'$P'.gw.names"; print ">g" j "x" n; next}{print}' > $P.frag.fa
$G/fragSim -n $NEX -f $LEN --seed $((SEED+1000+J)) -tmp $O $WIN 2> $P.fragSim_ex.log | awk -v j=$J 'NR%2==1{n++; print substr($0,2) > "'$P'.ex.names"; print ">e" j "x" n; next}{print}' >> $P.frag.fa
$G/deamSim -mapdamage $MIS double --seed $((SEED+2000+J)) $P.frag.fa > $P.deam.fa 2> $P.deamSim.log
for B in none damaged; do
  IN=$P.frag.fa; [ $B = damaged ] && IN=$P.deam.fa
  $G/adptSim -l 125 -f $AD -arts $P.$B.adpt.fa $IN 2> $P.$B.adptSim.log
  $G/art_illumina -ss HS25 -amp -na -i $P.$B.adpt.fa -l 125 -c 1 -rs $((SEED+3000+J)) -o $P.$B.art > $P.$B.art.log 2>&1
  rm $P.$B.adpt.fa
  AdapterRemoval --file1 $P.$B.art.fq --basename $P.$B.ar --trimns --trimqualities --minquality 20 --minlength 30 --gzip --threads 2 > $P.$B.ar.log 2>&1
done
