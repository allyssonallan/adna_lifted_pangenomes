#!/usr/bin/env bash
# Whole simulation chain for one profile, restartable (each step skips finished outputs). Detached; I/O steps in io_slot.
set -uo pipefail
p=$1; E=/home/test1/adna_clinical/revision_tracks/E; IO=/home/test1/adna_clinical/revision_tracks/io_slot.sh; cd $E
PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python3
$IO scripts/E_sim_run.sh $p || { echo SIM_FAILED; exit 1; }
$IO scripts/E_sim_map.sh cn1sim_$p sim/fastq/cn1sim.$p.fq.gz 40 || { echo MAP_FAILED; exit 1; }
mkdir -p sim/score/$p
for x in hs37d5:ind hs37d5:self grch38:ind grch38:self grch38:official; do tg=${x%%:*}; d=${x##*:}
  [ -s sim/score/$p/truth_${tg}_$d.npz ] || $PY scripts/E_truth_project.py sim/fastq/cn1sim.$p.truth.tsv.gz $tg $d sim/score/$p/truth_${tg}_$d.npz > sim/logs/truthproj_${p}_${tg}_$d.log 2>&1 &
done; wait
echo TRUTH_DONE
