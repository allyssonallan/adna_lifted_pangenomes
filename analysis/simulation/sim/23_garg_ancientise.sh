#!/usr/bin/env bash
# 'Ancientise' real reads with gargammel (S2 primary): 
#   fragSim --fq -f <length frequencies>   cuts every read to a fragment length drawn from the empirical aDNA length
#                                          distribution (read prefix; name and base qualities kept; one fragment per read)
#   deamSim -mapdamage <misincorporation.txt> double   adds the library's deamination (FASTA in/out, same order);
#                                          the original base qualities are re-attached by record order.
# level none      = Lindo300 lengths, no deamSim
#       user      = the SAME cut fragments (same fragSim seed) + deamSim with the Lindo300 mapDamage table
#       untreated = Enoque65 lengths + deamSim with the Enoque65 mapDamage table
# Usage: 23_garg_ancientise.sh <in.fq.gz> <level> <out.fq.gz> <seed>
set -euo pipefail
IN=$1; LVL=$2; OUT=$3; SEED=$4
G=${CONDA_ENVS_DIR:?set CONDA_ENVS_DIR (see config/config.env)}/gargammel/bin; W=$(cd "$(dirname "$0")/.." && pwd)
case $LVL in none|user) LEN=$W/s1/profiles/len_freq_user.tsv; MIS=$W/s1/mapdamage/Lindo300/misincorporation.txt;;
             untreated) LEN=$W/s1/profiles/len_freq_untreated.cap126.tsv; MIS=$W/s1/mapdamage/Enoque65/misincorporation.txt;; esac
T=${OUT%.fq.gz}.tmp
# fragSim --fq aborts if a read is shorter than the drawn length: keep only reads >= the longest length of the
# distribution (Lindo300: 100; Enoque65: capped at the 126-bp read length, longer fragments folded into 126)
CAP=$(tail -1 $LEN | cut -f1)
zcat $IN | awk -v c=$CAP '{h=$0; getline s; getline p; getline q; if(length(s)>=c){print h"\n"s"\n"p"\n"q} else d++} END{print d+0 > "'$T'.dropped_short"}' | bgzip -l 1 -c > $T.in.fq.gz
$G/fragSim --fq -f $LEN --seed $SEED $T.in.fq.gz > $T.cut.fq 2> $T.fragSim.log; rm $T.in.fq.gz
if [ $LVL = none ]; then bgzip -@2 -c $T.cut.fq > $OUT
else
  awk 'NR%4==1{print ">" substr($1,2)} NR%4==2{print}' $T.cut.fq > $T.cut.fa
  $G/deamSim -mapdamage $MIS double --seed $((SEED+7)) $T.cut.fa > $T.deam.fa 2> $T.deamSim.log
  paste <(paste - - < $T.deam.fa) <(awk 'NR%4==0' $T.cut.fq) | awk -F'\t' '{print "@" substr($1,2) "\n" $2 "\n+\n" $3}' | bgzip -@2 -c > $OUT
  # applied substitutions (C>T, G>A, other) for the methods table
  paste <(awk 'NR%2==0' $T.cut.fa) <(awk 'NR%2==0' $T.deam.fa) | awk -F'\t' '{n=length($1); b+=n; for(i=1;i<=n;i++){x=substr($1,i,1); y=substr($2,i,1); if(x!=y){if(x=="C"&&y=="T")ct++; else if(x=="G"&&y=="A")ga++; else o++}}} END{print "reads\t"NR"\nbases\t"b"\nct_applied\t"ct+0"\nga_applied\t"ga+0"\nother_substitutions\t"o+0}' > ${OUT%.fq.gz}.stats.tsv
  rm -f $T.cut.fa $T.deam.fa
fi
[ -f ${OUT%.fq.gz}.stats.tsv ] || awk 'NR%4==2{b+=length($0)} END{print "reads\t"NR/4"\nbases\t"b"\nct_applied\t0\nga_applied\t0\nother_substitutions\t0"}' $T.cut.fq > ${OUT%.fq.gz}.stats.tsv
echo -e "reads_dropped_shorter_than_max_fragment\t$(cat $T.dropped_short)" >> ${OUT%.fq.gz}.stats.tsv
rm -f $T.cut.fq $T.dropped_short $T.fragSim.log $T.deamSim.log
