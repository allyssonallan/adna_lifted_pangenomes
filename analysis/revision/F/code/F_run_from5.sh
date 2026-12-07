#!/usr/bin/env bash
# Steps 5-7 (relaunch 5 Dec 2026). The step-5 job still takes its I/O slot through io_slot.sh; before calling it we poll
# the slot locks every 2 s (lock taken and released at once) so that a free slot is not lost to the 20-s retry interval.
set -euo pipefail
cd /home/test1/adna_clinical/revision_tracks/F
E=/home/test1/.claude-science/conda/envs/leviosam/bin
D=/home/test1/adna_clinical/revision_tracks/io_slots
free_slot() { for i in 1 2 3 4; do if ( flock -n 9 ) 9>"$D/slot$i"; then return 0; fi; done; return 1; }
echo "$(date -Is) waiting for a free slot"
until free_slot; do sleep 2; done
/home/test1/adna_clinical/revision_tracks/io_slot.sh $E/python code/F_05_trace.py 2 > logs/F_05_trace.log 2>&1 && echo "STEP_END F_05 $(date -Is)" >> logs/F_05_trace.log
$E/python code/F_06_assemble.py > logs/F_06_assemble.log 2>&1 && echo "STEP_END F_06 $(date -Is)" >> logs/F_06_assemble.log
$E/python code/F_07_crosswalk_plot.py > logs/F_07_crosswalk_plot.log 2>&1 && echo "STEP_END F_07 $(date -Is)" >> logs/F_07_crosswalk_plot.log
echo "$(date -Is) all done"
