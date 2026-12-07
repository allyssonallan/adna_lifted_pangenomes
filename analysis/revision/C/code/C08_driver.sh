#!/usr/bin/env bash
# real-library negative-control lifts (Lindo125 also through the full wrapper, equivalence), then the join C09.
# Restart 2: each worker runs its share of the library loop in ONE io_slot acquisition (per-library acquisitions were
# starved). 5 Dec 18:58: two workers in two slots (slot cap raised to 8), then C09 here.
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C08_driver.log) 2>&1
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
until [ -s chains/hs37d5-grch38.ucsc.defer_target.bed ] && [ -s chains/grch38-hs37d5.ucsc.defer_target.bed ] && [ -s chains/grch38-hs37d5.ucsc.commit_source.bed ] && [ -s chains/hs37d5-grch38.ucsc.commit_source.bed ]; do sleep 60; done
../io_slot.sh scripts/C08_all.sh 0 2 & p0=$!
../io_slot.sh scripts/C08_all.sh 1 2 & p1=$!
wait $p0; wait $p1
n=$(ls real/hashes/*.npz 2>/dev/null | wc -l); echo "hash files: $n (expected 48)"
if [ ! -s real/C_real_decomposition_pooled.tsv ]; then
  echo "$(date -Is) start C09"; python scripts/C09_real_join.py real/C_real_decomposition.tsv > logs/C09_real_join.log 2>&1 && echo "$(date -Is) end C09" || { echo "$(date -Is) FAILED C09"; exit 1; }
fi
echo ALLDONE
