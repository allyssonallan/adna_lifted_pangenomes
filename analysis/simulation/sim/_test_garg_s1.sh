#!/usr/bin/env bash
# small end-to-end test of the gargammel S1 chain + truth builder (not part of the pipeline)
set -eu
W=$(pwd); R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}; T=/dev/shm/gtest; mkdir -p $T/garg
for j in 0 1; do
  sim/21_gargammel_chain.sh user $j 20000 5000 $W/s1/genome/HG01566.diploid.fa $W/s1/genome/HG01566.exome_windows.fa $W/s1/profiles/len_freq_user.tsv $W/s1/mapdamage/Lindo300/misincorporation.txt $T/garg 99 &
done; wait
ls $T/garg | wc -l
python sim/22_garg_truth.py $T/garg user s1/genome HG01566 $R/refs/hs37d5/hs37d5.fa.fai none,damaged $T/sim.user GT
zcat $T/sim.user.damaged.truth.tsv.gz | head -4
mkdir -p test/gtest; cp $T/sim.user.*.truth.tsv.gz test/gtest/; zcat $T/sim.user.damaged.fq.gz | head -200000 | gzip > test/gtest/damaged.head.fq.gz; zcat $T/sim.user.none.fq.gz | head -200000 | gzip > test/gtest/none.head.fq.gz
grep -E "Total number of reads|retained reads|well aligned" $T/garg/user.j0.none.ar.settings
python sim/_check_truth.py $T/sim.user.none.fq.gz $T/sim.user.none.truth.tsv.gz $R/refs/hs37d5/hs37d5.fa 5000
python sim/_check_truth.py $T/sim.user.damaged.fq.gz $T/sim.user.damaged.truth.tsv.gz $R/refs/hs37d5/hs37d5.fa 5000
zcat $T/sim.user.none.truth.tsv.gz | awk -F'\t' 'NR>1{n[$2]++; s[$2]+=$8; t5+=($14>0); ar+=$16; t3+=$17; m[$7]++} END{for(k in n) print k, n[k], s[k]/n[k]; print "trim5>0", t5, "adapter_remnant", ar, "trimmed_3p", t3; for(k in m) print "strand", k, m[k]}'
