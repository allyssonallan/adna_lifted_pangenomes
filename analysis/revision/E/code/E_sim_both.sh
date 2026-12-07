#!/usr/bin/env bash
# Second restart (5 Dec 2026): both profiles in one unit, holding at most one io slot at a time.
# Simulate user, untreated; then map+lift each (io_slot); truth projections (CPU, no BAM) run in the background
# while the next profile maps. Every step skips finished outputs (restartable).
set -uo pipefail
E=/home/test1/adna_clinical/revision_tracks/E; IO=/home/test1/adna_clinical/revision_tracks/io_slot.sh; cd $E
PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python3
for p in user untreated; do $IO scripts/E_sim_run.sh $p || { echo SIM_FAILED $p; exit 1; }; done
truth() { p=$1; mkdir -p sim/score/$p
  for x in hs37d5:ind hs37d5:self grch38:ind grch38:self grch38:official; do tg=${x%%:*}; d=${x##*:}
    [ -s sim/score/$p/truth_${tg}_$d.npz ] || $PY scripts/E_truth_project.py sim/fastq/cn1sim.$p.truth.tsv.gz $tg $d sim/score/$p/truth_${tg}_$d.npz > sim/logs/truthproj_${p}_${tg}_$d.log 2>&1 &
  done; wait; echo TRUTH_DONE $p; }
truth user & truth untreated &
for p in user untreated; do $IO scripts/E_sim_map.sh cn1sim_$p sim/fastq/cn1sim.$p.fq.gz 40 || { echo MAP_FAILED $p; exit 1; }; done
wait
echo SIM_BOTH_DONE
