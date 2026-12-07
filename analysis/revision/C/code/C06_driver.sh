#!/usr/bin/env bash
# Restart 2: after the GRC lifts and caches (C13 QUEUE_DONE), run the analysis of each simulated read set from the
# per-read caches (no BAM reading left, so no io_slot). Restart-safe: finished read sets are skipped.
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C06_driver.log) 2>&1
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
until grep -q QUEUE_DONE logs/C13_grc_queue.log 2>/dev/null; do sleep 60; done
for S in simL_user simE_untreated simL_none; do
  [ -s sim/results/C_arms.$S.tsv ] && { echo "exists C_arms.$S.tsv"; continue; }
  echo "$(date -Is) start $S"
  python scripts/C06_sim_analysis.py $S >> logs/C06.$S.log 2>&1 && echo "$(date -Is) end $S" || echo "FAILED C06 $S"
done
echo ALLDONE
