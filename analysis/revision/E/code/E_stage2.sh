#!/usr/bin/env bash
# Stage 2 (second restart, 5 Dec 2026): wait for the four GenMap runs -> build/compare defer BEDs -> wait for the
# simulation unit -> lift the simulated reads with the CN1-specific defer BEDs (io_slot) -> score both profiles (io_slot)
# -> summary tables/plots. Every step skips finished outputs.
set -uo pipefail
E=/home/test1/adna_clinical/revision_tracks/E; R=/home/test1/adna_clinical/revision_tracks; IO=$R/io_slot.sh; cd $E
C=/home/test1/adna_clinical/leviosam2_experiments/chains_full; PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python3
until [ -e defer/genmap_map/cn1.k100.e1.done ] && [ -e defer/genmap_map/chm13.k100.e1.done ] && [ -e defer/genmap_map/hs37d5.k100.e1.done ] && [ -e defer/genmap_map/grch38.k100.e1.done ]; do
  grep -qE "END rt-E-genmap-[a-z0-9]+ rc=[1-9]" $R/_logs/launch.log && { echo "GENMAP_FAILED"; exit 1; }
  sleep 120; done
scripts/E_defer_all.sh || { echo DEFER_FAILED; exit 1; }
until grep -q "SIM_BOTH_DONE" $R/_logs/E-sim.log; do
  grep -qE "END rt-E-sim rc=[1-9]|SIM_FAILED|MAP_FAILED" $R/_logs/launch.log $R/_logs/E-sim.log && { echo "SIM_UNIT_FAILED"; exit 1; }
  sleep 120; done
export CN1DEFER="cn1d:hs37d5:$C/cn1-hs37d5.selfbuilt:$E/defer/cn1-hs37d5.selfbuilt.cn1_defer_target.bed cn1d:grch38:$C/cn1-grch38.selfbuilt:$E/defer/cn1-grch38.selfbuilt.cn1_defer_target.bed cn1offd:grch38:$C/cn1-grch38.official:$E/defer/cn1-grch38.official.cn1_defer_target.bed"
for p in user untreated; do $IO scripts/E_sim_map.sh cn1sim_$p sim/fastq/cn1sim.$p.fq.gz 40 || { echo MAP2_FAILED $p; exit 1; }; done
for p in user untreated; do $IO scripts/E_sim_score.sh $p > sim/logs/score_$p.log 2>&1 || { echo SCORE_FAILED $p; exit 1; }; done
$PY scripts/E_summarize_sim.py && echo STAGE2_DONE
