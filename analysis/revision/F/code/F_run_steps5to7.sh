#!/usr/bin/env bash
# Steps 5-7, second relaunch (5 Dec 2026), started through _maint/launch.sh as systemd user unit rt-F-steps5to7.
# Restart-safe: a step whose log already ends with its STEP_END marker is skipped; an unfinished step is re-run from
# scratch (each step writes its outputs only at the end). Step 5 reads BAMs and holds one I/O slot via io_slot.sh.
set -euo pipefail
cd /home/test1/adna_clinical/revision_tracks/F
E=/home/test1/.claude-science/conda/envs/leviosam/bin
IO=/home/test1/adna_clinical/revision_tracks/io_slot.sh
run() {  # run <logname> <io:0|1> <script> [args]
  local n=$1 io=$2; shift 2
  if grep -q "^STEP_END" "logs/$n.log" 2>/dev/null; then echo "$(date -Is) skip $n (STEP_END present)"; return 0; fi
  echo "$(date -Is) start $n"
  if [ "$io" = 1 ]; then "$IO" "$E/python" "$@" > "logs/$n.log" 2>&1; else "$E/python" "$@" > "logs/$n.log" 2>&1; fi
  echo "STEP_END ${n:0:4} $(date -Is)" >> "logs/$n.log"
  echo "$(date -Is) end $n"
}
echo "$(date -Is) driver start"
run F_05_trace 1 code/F_05_trace.py 2
run F_06_assemble 0 code/F_06_assemble.py
run F_07_crosswalk_plot 0 code/F_07_crosswalk_plot.py
echo "$(date -Is) all done"
