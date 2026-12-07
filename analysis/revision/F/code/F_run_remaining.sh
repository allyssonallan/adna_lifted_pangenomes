#!/usr/bin/env bash
# Driver for steps 4-7 after the session restart of 5 Dec 2026 (fully detached; each step logs and ends with a marker)
set -euo pipefail
cd /home/test1/adna_clinical/revision_tracks/F
E=/home/test1/.claude-science/conda/envs/leviosam/bin
echo "$(date -Is) start"
$E/python code/F_04_copies.py > logs/F_04_copies.log 2>&1 && echo "STEP_END F_04 $(date -Is)" >> logs/F_04_copies.log
/home/test1/adna_clinical/revision_tracks/io_slot.sh $E/python code/F_05_trace.py 2 > logs/F_05_trace.log 2>&1 && echo "STEP_END F_05 $(date -Is)" >> logs/F_05_trace.log
$E/python code/F_06_assemble.py > logs/F_06_assemble.log 2>&1 && echo "STEP_END F_06 $(date -Is)" >> logs/F_06_assemble.log
$E/python code/F_07_crosswalk_plot.py > logs/F_07_crosswalk_plot.log 2>&1 && echo "STEP_END F_07 $(date -Is)" >> logs/F_07_crosswalk_plot.log
echo "$(date -Is) all done"
