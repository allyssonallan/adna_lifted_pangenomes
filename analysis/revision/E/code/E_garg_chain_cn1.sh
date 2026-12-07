#!/usr/bin/env bash
# gargammel chain for CN1-origin reads (one slice). Copy of analysis/simulation/sim/21_gargammel_chain.sh with two
# changes: (1) source genome = CN1 v1.0.1 nuclear chromosomes (haploid 'combine' assembly, maskedY) and CN1 CDS+-100 bp
# windows instead of the hs37d5-based diploid donor; (2) only the damaged branch is produced (no no-damage control).
# Usage: E_garg_chain_cn1.sh <profile> <job> <n_gw> <n_exome> <genome.fa> <windows.fa> <len_freq.tsv> <misinc.txt> <outdir> <seed>
set -euo pipefail
PROF=$1; J=$2; NGW=$3; NEX=$4; DIP=$5; WIN=$6; LEN=$7; MIS=$8; O=$9; SEED=${10}
G=/home/test1/.claude-science/conda/envs/gargammel/bin; AR=/home/test1/.claude-science/conda/envs/leviosam/bin/AdapterRemoval
AD=AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG
P=$O/$PROF.j$J; mkdir -p $O
$G/fragSim -n $NGW -f $LEN --seed $((SEED+J)) -tmp $O $DIP 2> $P.fragSim_gw.log | awk -v j=$J 'NR%2==1{n++; print substr($0,2) > "'$P'.gw.names"; print ">g" j "x" n; next}{print}' > $P.frag.fa
$G/fragSim -n $NEX -f $LEN --seed $((SEED+1000+J)) -tmp $O $WIN 2> $P.fragSim_ex.log | awk -v j=$J 'NR%2==1{n++; print substr($0,2) > "'$P'.ex.names"; print ">e" j "x" n; next}{print}' >> $P.frag.fa
$G/deamSim -mapdamage $MIS double --seed $((SEED+2000+J)) $P.frag.fa > $P.deam.fa 2> $P.deamSim.log
B=damaged; IN=$P.deam.fa
$G/adptSim -l 125 -f $AD -arts $P.$B.adpt.fa $IN 2> $P.$B.adptSim.log
$G/art_illumina -ss HS25 -amp -na -i $P.$B.adpt.fa -l 125 -c 1 -rs $((SEED+3000+J)) -o $P.$B.art > $P.$B.art.log 2>&1
rm $P.$B.adpt.fa
$AR --file1 $P.$B.art.fq --basename $P.$B.ar --trimns --trimqualities --minquality 20 --minlength 30 --gzip --threads 2 > $P.$B.ar.log 2>&1
echo done $PROF $J
