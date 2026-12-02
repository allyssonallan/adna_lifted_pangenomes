#!/usr/bin/env bash
# S1 end-to-end in one cell. All large intermediates live on a RAM disk (/dev/shm) because the shared ZFS pool
# was I/O-saturated (6-17 MB/s) during this run; only tables, logs and (at the end) the FASTQs/truth go to the workspace.
# Env: SIMULATOR=gargammel (default, primary) | own (cross-check); PERSIST=1 copies FASTQs+truth to the workspace.
# Usage: run_s1.sh <n_gw> <n_exome> <threads> <tag> [chunk_reads]
set -uo pipefail
NGW=$1; NEX=$2; TH=$3; TAGX=$4; CHUNK=${5:-1500000}
W=$(pwd); R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}; P=$W/packdir/pack
T=/dev/shm/s1_$TAGX; mkdir -p $T $W/s1/$TAGX/score $W/s1/$TAGX/maplogs
sim/memgate.sh s1_${TAGX}_simulate
if [ "${SIMULATOR:-gargammel}" = "gargammel" ]; then
  # PRIMARY simulator: gargammel (fragSim -> deamSim -> adptSim -> ART) + AdapterRemoval; 8 parallel slices per profile
  if [ -z "${PRESIM:-}" ]; then K=8   # PRESIM=<dir> re-uses FASTQs + truth written earlier by SIMONLY=1
  for PR in user:Lindo300:len_freq_user.tsv untreated:Enoque65:len_freq_untreated.tsv; do IFS=: read prof lib lenf <<< "$PR"
    for j in $(seq 0 $((K-1))); do echo "$prof $j $((NGW/K)) $((NEX/K)) $W/s1/genome/HG01566.diploid.fa $W/s1/genome/HG01566.exome_windows.fa $W/s1/profiles/$lenf $W/s1/mapdamage/$lib/misincorporation.txt $T/garg 20261201"; done
  done > $T/garg_jobs.txt
  xargs -P ${SIMJOBS:-16} -L 1 sim/21_gargammel_chain.sh < $T/garg_jobs.txt || { echo GARGAMMEL_CHAIN_FAILED; exit 1; }
  python sim/22_garg_truth.py $T/garg user s1/genome HG01566 $R/refs/hs37d5/hs37d5.fa.fai none,damaged $T/sim.user GL300 > $W/s1/$TAGX/truth_user.log 2>&1 &
  python sim/22_garg_truth.py $T/garg untreated s1/genome HG01566 $R/refs/hs37d5/hs37d5.fa.fai none,damaged $T/sim.untreated GE65 > $W/s1/$TAGX/truth_untreated.log 2>&1 &
  wait
  cat $W/s1/$TAGX/truth_user.log $W/s1/$TAGX/truth_untreated.log
  mkdir -p $W/s1/$TAGX/garglogs
  for pb in user.none user.damaged untreated.none untreated.damaged; do
    cat $T/garg/${pb%%.*}.j*.${pb##*.}.ar.settings | grep -E "Total number of reads|Number of retained reads|Number of well aligned reads|Number of discarded mate 1|Number of retained nucleotides" | awk -F': ' -v k=$pb '{s[$1]+=$2} END{for(x in s) print k"\t"x"\t"s[x]}'
  done > $W/s1/$TAGX/garglogs/adapterremoval_totals.tsv
  cp $T/garg/user.j0.*.log $T/garg/user.j0.none.ar.settings $W/s1/$TAGX/garglogs/ 2>/dev/null
  rm -rf $T/garg
  if [ -n "${SIMONLY:-}" ]; then mkdir -p $W/s1/$TAGX/fastq; cp $T/sim.*.fq.gz $T/sim.*.truth.tsv.gz $W/s1/$TAGX/fastq/; ls -la $W/s1/$TAGX/fastq; exit 0; fi
  else cp $PRESIM/sim.*.fq.gz $PRESIM/sim.*.truth.tsv.gz $T/; fi
  TN_U=$T/sim.user.none.truth.tsv.gz; TD_U=$T/sim.user.damaged.truth.tsv.gz; TN_E=$T/sim.untreated.none.truth.tsv.gz; TD_E=$T/sim.untreated.damaged.truth.tsv.gz
else
  # CROSS-CHECK simulator: the project's own simulator (03_adna_sim.py); reads are emitted already trimmed
  /usr/bin/time -v -o $W/s1/$TAGX/simulate.time python sim/03_adna_sim.py s1/genome HG01566 $R/refs/hs37d5/hs37d5.fa s1/profiles user,untreated $NGW $NEX \
      $P/hs37d5/strata/cds.bed $T/sim L300,E65 20261201 > $W/s1/$TAGX/simulate.log 2>&1 || { echo SIM_FAILED; tail -n 5 $W/s1/$TAGX/simulate.log; exit 1; }
  tail -n 2 $W/s1/$TAGX/simulate.log
  TN_U=$T/sim.user.truth.tsv.gz; TD_U=$TN_U; TN_E=$T/sim.untreated.truth.tsv.gz; TD_E=$TN_E
fi
ls -la $T
printf "simL_none\t$T/sim.user.none.fq.gz\nsimL_user\t$T/sim.user.damaged.fq.gz\nsimE_none\t$T/sim.untreated.none.fq.gz\nsimE_untreated\t$T/sim.untreated.damaged.fq.gz\n" > $T/sheet.tsv
if [ -n "${SKIP:-}" ]; then grep -v -w "$SKIP" $T/sheet.tsv > $T/sheet.tmp; mv $T/sheet.tmp $T/sheet.tsv; fi   # e.g. SKIP=simE_none
sim/memgate.sh s1_${TAGX}_map
python sim/05_map_arms.py $T/sheet.tsv $T/map $TH $CHUNK all 2>&1 | tee $W/s1/$TAGX/map_driver.log | tail -8
cp $T/map/logs/progress.tsv $W/s1/$TAGX/maplogs/; for s in simL_none simL_user simE_none simE_untreated; do cp $T/map/bams/$s/*.flagstat $T/map/bams/$s/*.split_counts.tsv $T/map/bams/$s/*.lift.log $W/s1/$TAGX/maplogs/ 2>/dev/null; done
# sensitivity arm: project wrapper + `-S lifted` (unliftable reads deferred instead of committed unmapped), hs37d5 target
sim/memgate.sh s1_${TAGX}_Slifted
for s in $(cut -f1 $T/sheet.tsv); do for src in chm13:chm13v2-hs37d5 cn1:cn1-hs37d5.selfbuilt; do
  echo "$s ${src%%:*} $R/chains_full/${src##*:}"; done; done | xargs -P 3 -L 1 bash -c 'SRC=$1 SEED=32 sim/04b_leviosam2_adna_Slifted.sh $0 '$T'/map/bams/$0/$0.$1.bam $2.clft '$R'/refs/hs37d5/hs37d5.fa hs37d5 $2.commit_source.bed $2.defer_target.bed '$T'/map/bams/$0 25 5 16 || echo SLIFTED_FAILED $0 $1'
# strata list
{ for f in $P/hs37d5/strata/*.bed; do n=$(basename $f .bed); echo -e "$n\t$f"; done
  echo -e "cmrg_genes\t$P/hs37d5/cmrg_genes.bed"; echo -e "clinvar_plp2star_sites\t$P/hs37d5/clinvar_plp2star_sites.bed"
  echo -e "cds_x_cmrg_genes\t$T/cds_x_cmrg.bed"
  for n in liftable_from_chm13 not_liftable_from_chm13 liftable_from_cn1 not_liftable_from_cn1; do echo -e "$n\t$W/s1/strata/$n.bed"; done; } > $T/strata.tsv
bedtools intersect -a $P/hs37d5/strata/cds.bed -b $P/hs37d5/cmrg_genes.bed | sort -k1,1 -k2,2n | bedtools merge > $T/cds_x_cmrg.bed
sim/memgate.sh s1_${TAGX}_score
for SP in simL_none:Lindo300:none:$TN_U simL_user:Lindo300:user:$TD_U simE_none:Enoque65:none:$TN_E simE_untreated:Enoque65:untreated:$TD_E; do IFS=: read S lib d truth <<< "$SP"
  [ -d $T/map/bams/$S ] || continue
  ( B=$T/map/bams/$S
    sim/06a_truth_to_grch38.sh $truth $W/ref_aux/b37_to_GRCh38.ensembl.chain $T/truth38.$S.tsv
    { echo -e "length_profile\tdamage_level\tarm\tcoord\tbam"
      echo -e "$lib\t$d\tdirect_hs37d5\ths37d5\t$B/$S.hs37d5.bam"; echo -e "$lib\t$d\tchm13_to_hs37d5\ths37d5\t$B/$S.chm13_to_hs37d5-final.bam"; echo -e "$lib\t$d\tcn1_to_hs37d5\ths37d5\t$B/$S.cn1_to_hs37d5-final.bam"
      echo -e "$lib\t$d\tchm13_to_hs37d5_Slifted\ths37d5\t$B/$S.chm13_to_hs37d5.Slifted-final.bam"; echo -e "$lib\t$d\tcn1_to_hs37d5_Slifted\ths37d5\t$B/$S.cn1_to_hs37d5.Slifted-final.bam"
      echo -e "$lib\t$d\tdirect_grch38\tgrch38\t$B/$S.grch38.bam"; echo -e "$lib\t$d\tchm13_to_grch38\tgrch38\t$B/$S.chm13_to_grch38-final.bam"; echo -e "$lib\t$d\tcn1_to_grch38\tgrch38\t$B/$S.cn1_to_grch38-final.bam"; } > $T/arms.$S.tsv
    python sim/06_score_mapping.py $truth $T/truth38.$S.tsv $T/strata.tsv $T/arms.$S.tsv $W/s1/$TAGX/score/$lib.$d > $W/s1/$TAGX/score/$lib.$d.log 2>&1 || echo SCORE_FAILED $S ) &
done; wait
for f in $W/s1/$TAGX/score/*.log; do tail -n 2 $f; done; ls -la $W/s1/$TAGX/score
# persist FASTQs + truth (slow disk; done last)
if [ "${PERSIST:-1}" = "1" ]; then mkdir -p $W/s1/$TAGX/fastq; cp $T/sim.*.fq.gz $T/sim.*.truth.tsv.gz $W/s1/$TAGX/fastq/; fi
if [ -n "${S3:-}" ]; then
  sim/10_time_cost.sh simL_user $T/sim.user.damaged.fq.gz $T/s3 16; mkdir -p $W/s3; cp $T/s3/timings.tsv $W/s3/timings_simL_user.tsv; cp $T/s3/*.time $W/s3/ 2>/dev/null
fi
sim/memgate.sh s1_${TAGX}_done 0; df -h /dev/shm | tail -1
