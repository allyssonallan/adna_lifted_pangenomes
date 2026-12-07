#!/usr/bin/env bash
# Detached waiter: when run_full.py has finished with 0 failures and all 8 BAMs pass samtools quickcheck, run the
# Enoque65 post-processing (G50) under an I/O slot.
G=/home/test1/adna_clinical/revision_tracks/G; L=$G/logs/G03_restart_split_map.log
until grep -q MAP_LIFT_FINISHED $L; do sleep 120; done
if ! grep -q "finished: .* 0 failed" $L; then echo "run_full reported failures; not starting G50"; exit 1; fi
B=$G/root/full/bams/Enoque65; export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
for a in hs37d5 grch38 chm13 cn1 chm13_to_hs37d5-final chm13_to_grch38-final cn1_to_hs37d5-final cn1_to_grch38-final; do
  samtools quickcheck $B/Enoque65.$a.bam || { echo "quickcheck failed $a"; exit 1; }; done
echo "BAMs ok $(date -Is)"
/home/test1/adna_clinical/revision_tracks/io_slot.sh $G/scripts/G50_post_enoque65.sh > $G/logs/G50_post_enoque65.log 2>&1 && echo POST_OK || echo POST_FAIL
