#!/usr/bin/env bash
# Restart 2 (17:59): all remaining BAM/FASTQ work on the simulated reads in ONE io_slot acquisition, run in sequence.
# Reason: per-job io_slot calls from C01/C05/C07 drivers were starved for >1 h by other tracks' back-to-back short jobs.
# Launched as: ../io_slot.sh scripts/C12_sim_queue.sh   (no nested io_slot calls inside). Every step skips finished outputs.
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C12_sim_queue.log) 2>&1
FQD=/home/test1/adna_clinical/revision_tracks/_inputs/ws/1dd3727b-4999-4182-be20-08b75bb47c76/s1/garg/fastq
declare -A FQ=([simL_user]=$FQD/sim.user.damaged.fq.gz [simE_untreated]=$FQD/sim.untreated.damaged.fq.gz [simL_none]=$FQD/sim.user.none.fq.gz)
map(){ echo "$(date -Is) start map $1 $2"; scripts/C01_map_sim.sh $1 ${FQ[$1]} $2 sim 5 >> logs/map.$1.$2.log 2>&1 && echo "$(date -Is) end map $1 $2" || echo "$(date -Is) FAILED map $1 $2"; }
lift(){ echo "$(date -Is) start lift $*"; scripts/C05_lift_sim.sh $1 $2 $3 40 $4 >> logs/lift.$1.${2}_to_$3.log 2>&1 && echo "$(date -Is) end lift $*" || echo "$(date -Is) FAILED lift $*"; }
up(){ echo "$(date -Is) start upstream $1"; scripts/C07_upstream.sh $1 ${FQ[$1]} 40 >> logs/upstream.$1.log 2>&1 && echo "$(date -Is) end upstream $1" || echo "$(date -Is) FAILED upstream $1"; }
for S in simL_user simE_untreated; do for R in hs37d5 chm13 cn1 grch38; do map $S $R; done; done
rm -rf tmp/chunks/simL_user tmp/chunks/simE_untreated
for S in simL_user simE_untreated; do lift $S chm13 hs37d5 both; lift $S cn1 hs37d5 both; lift $S chm13 grch38 wrapper; lift $S cn1 grch38 wrapper; done
up simL_user; up simE_untreated
for R in hs37d5 chm13 cn1 grch38; do map simL_none $R; done
rm -rf tmp/chunks/simL_none
S=simL_none; lift $S chm13 hs37d5 both; lift $S cn1 hs37d5 both; lift $S chm13 grch38 wrapper; lift $S cn1 grch38 wrapper
echo "$(date -Is) QUEUE_DONE"
