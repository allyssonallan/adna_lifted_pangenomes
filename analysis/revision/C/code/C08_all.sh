#!/usr/bin/env bash
# run under one io_slot: C08_real_lift.sh for the 24 libraries (Brazil2/12 excluded as in T38).
# Usage: C08_all.sh [worker nworkers]   with arguments, only libraries with index % nworkers == worker, and no C09
# (C08_driver.sh runs 2 workers in 2 slots, then C09; split added 5 Dec 2026 18:58 when the slot cap went to 8).
cd /home/test1/adna_clinical/revision_tracks/C
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
mkdir -p real/logs
K=${1:-0}; M=${2:-1}
LIBS=$(ls /home/test1/adna_clinical/leviosam2_experiments/full/bams | grep -v -E "^Brazil(2|12)$")
i=0
for S in $LIBS; do
  if [ $((i % M)) -eq "$K" ]; then
    echo "$(date -Is) start $S (worker $K/$M)"
    if [ $S = Lindo125 ]; then F=1; else F=0; fi
    FULL=$F scripts/C08_real_lift.sh $S 40 >> real/logs/$S.driver.log 2>&1 && echo "$(date -Is) end $S" || echo "$(date -Is) FAILED $S"
  fi
  i=$((i + 1))
done
[ $# -ge 2 ] && exit 0
n=$(ls real/hashes/*.npz 2>/dev/null | wc -l); echo "hash files: $n (expected 48)"
if [ ! -s real/C_real_decomposition_pooled.tsv ]; then
  echo "$(date -Is) start C09"; python scripts/C09_real_join.py real/C_real_decomposition.tsv > logs/C09_real_join.log 2>&1 && echo "$(date -Is) end C09" || echo "$(date -Is) FAILED C09"
fi
