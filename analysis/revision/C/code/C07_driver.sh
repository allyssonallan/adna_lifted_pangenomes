#!/usr/bin/env bash
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C07_driver.log) 2>&1
until grep -q ALLDONE logs/C01_run_map_all.log; do sleep 60; done
for SP in simL_user:/home/test1/adna_clinical/revision_tracks/_inputs/ws/1dd3727b-4999-4182-be20-08b75bb47c76/s1/garg/fastq/sim.user.damaged.fq.gz simE_untreated:/home/test1/adna_clinical/revision_tracks/_inputs/ws/1dd3727b-4999-4182-be20-08b75bb47c76/s1/garg/fastq/sim.untreated.damaged.fq.gz; do S=${SP%%:*}
  echo $(date -Is) start $S; ../io_slot.sh scripts/C07_upstream.sh $S ${SP#*:} 40 > logs/upstream.$S.log 2>&1 || echo FAILED $S; echo $(date -Is) end $S; done
echo ALLDONE
