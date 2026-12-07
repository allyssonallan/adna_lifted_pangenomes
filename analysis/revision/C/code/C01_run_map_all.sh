#!/usr/bin/env bash
# Driver: 3 simulated read sets x 4 references, each job under one machine-wide I/O slot.
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C01_run_map_all.log) 2>&1
for SP in simL_user:/home/test1/adna_clinical/revision_tracks/_inputs/ws/1dd3727b-4999-4182-be20-08b75bb47c76/s1/garg/fastq/sim.user.damaged.fq.gz simE_untreated:/home/test1/adna_clinical/revision_tracks/_inputs/ws/1dd3727b-4999-4182-be20-08b75bb47c76/s1/garg/fastq/sim.untreated.damaged.fq.gz simL_none:/home/test1/adna_clinical/revision_tracks/_inputs/ws/1dd3727b-4999-4182-be20-08b75bb47c76/s1/garg/fastq/sim.user.none.fq.gz; do
  S=${SP%%:*}; FQ=${SP#*:}
  for REF in hs37d5 chm13 cn1 grch38; do
    echo "$(date -Is) start $S $REF"
    ../io_slot.sh scripts/C01_map_sim.sh $S $FQ $REF sim 5 >> logs/map.$S.$REF.log 2>&1 || echo "FAILED $S $REF"
    echo "$(date -Is) end $S $REF"
  done
  rm -rf tmp/chunks/$S
done
echo ALLDONE
