#!/usr/bin/env bash
# Restart 2: deliverable tables and plots (C10) once the simulated analyses (C06) and the real-library join (C08/C09) are done.
cd /home/test1/adna_clinical/revision_tracks/C
exec > >(tee -a logs/C11_finish.log) 2>&1
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
until grep -q ALLDONE logs/C08_driver.log 2>/dev/null && grep -q ALLDONE logs/C06_driver.log 2>/dev/null; do sleep 60; done
python scripts/C10_tables_plots.py > logs/C10_tables_plots.log 2>&1 && echo "$(date -Is) C10 done" || { echo "FAILED C10"; exit 1; }
echo ALLDONE
