#!/usr/bin/env bash
# Restart 2: GRC<->GRC negative-control lifts on the three simulated read sets, then the per-read caches (C06a) of all
# simulated BAMs, in ONE io_slot acquisition. Launched as: ../io_slot.sh scripts/C13_grc_queue.sh (after C12 and the
# GRC BEDs exist; see C13_driver.sh). Every step skips finished outputs.
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C13_grc_queue.log) 2>&1
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
lift(){ echo "$(date -Is) start lift $*"; scripts/C05_lift_sim.sh $1 $2 $3 40 $4 >> logs/lift.$1.${2}_to_$3.log 2>&1 && echo "$(date -Is) end lift $*" || echo "$(date -Is) FAILED lift $*"; }
for S in simL_user simE_untreated simL_none; do lift $S grch38 hs37d5 both; lift $S hs37d5 grch38 wrapper; done
for S in simL_user simE_untreated simL_none; do
  echo "$(date -Is) start cache $S"; python scripts/C06a_cache.py $S >> logs/C06a_cache.$S.log 2>&1 && echo "$(date -Is) end cache $S" || echo "$(date -Is) FAILED cache $S"
done
echo "$(date -Is) QUEUE_DONE"
