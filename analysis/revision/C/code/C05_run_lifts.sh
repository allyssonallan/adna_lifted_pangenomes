#!/usr/bin/env bash
# Driver: lifts on the simulated read sets as soon as their inputs exist; each lift under one I/O slot.
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C05_run_lifts.log) 2>&1
B=sim/bams
waitfor(){ until [ -s "$1" ]; do sleep 30; done; }
run(){ S=$1; SRC=$2; TGT=$3; WHAT=$4
  waitfor $B/$S/$S.$SRC.bam.bai; waitfor $B/$S/$S.$TGT.bam.bai
  case $SRC$TGT in grch38hs37d5|hs37d5grch38) waitfor chains/$SRC-$TGT.ucsc.defer_target.bed; waitfor chains/$SRC-$TGT.ucsc.commit_source.bed;; esac
  echo "$(date -Is) start $S $SRC $TGT $WHAT"
  ../io_slot.sh scripts/C05_lift_sim.sh $S $SRC $TGT 40 $WHAT > logs/lift.$S.${SRC}_to_$TGT.log 2>&1 || echo "FAILED $S $SRC $TGT"
  echo "$(date -Is) end $S $SRC $TGT"; }
# order (restart 2): the USER and untreated sets first, the no-damage set last (its mappings come last)
for S in simL_user simE_untreated; do
  run $S chm13 hs37d5 both; run $S cn1 hs37d5 both; run $S chm13 grch38 wrapper; run $S cn1 grch38 wrapper
done
for S in simL_user simE_untreated; do
  run $S grch38 hs37d5 both; run $S hs37d5 grch38 wrapper
done
S=simL_none
run $S chm13 hs37d5 both; run $S cn1 hs37d5 both; run $S grch38 hs37d5 both; run $S hs37d5 grch38 wrapper; run $S chm13 grch38 wrapper; run $S cn1 grch38 wrapper
echo ALLDONE
