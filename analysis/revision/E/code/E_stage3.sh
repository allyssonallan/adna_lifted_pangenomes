#!/usr/bin/env bash
# Stage 3 (coordinator, 7 Dec 2026): redo the simulated-read arm that failed on 5 Dec (E_sim_map.sh bugs: the chunk
# clean-up glob c*.$r.bam also deleted the merged BAMs, and the lift step replaced the CN1 BAM by a self-link).
# Map + all lifts (standard and CN1-specific defer BEDs) for both profiles (io_slot) -> score (io_slot) -> summary.
set -uo pipefail
E=/home/test1/adna_clinical/revision_tracks/E; R=/home/test1/adna_clinical/revision_tracks; IO=$R/io_slot.sh; cd $E
C=/home/test1/adna_clinical/leviosam2_experiments/chains_full; PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python3
export CN1DEFER="cn1d:hs37d5:$C/cn1-hs37d5.selfbuilt:$E/defer/cn1-hs37d5.selfbuilt.cn1_defer_target.bed cn1d:grch38:$C/cn1-grch38.selfbuilt:$E/defer/cn1-grch38.selfbuilt.cn1_defer_target.bed cn1offd:grch38:$C/cn1-grch38.official:$E/defer/cn1-grch38.official.cn1_defer_target.bed"
for p in user untreated; do $IO scripts/E_sim_map.sh cn1sim_$p sim/fastq/cn1sim.$p.fq.gz 40 || { echo MAP3_FAILED $p; exit 1; }; done
for p in user untreated; do $IO scripts/E_sim_score.sh $p > sim/logs/score_$p.log 2>&1 || { echo SCORE_FAILED $p; exit 1; }; done
$PY scripts/E_summarize_sim.py && echo STAGE3_DONE
