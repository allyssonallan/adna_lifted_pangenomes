#!/usr/bin/env bash
# B2 driver (5 Dec restart): phase 1 pulls the shared-in-four reads of all 24 primary libraries (while the YAO/HG002
# indexes build), phase 2 maps them to HG002 and YAO. Both phases skip finished outputs. Usage: B2_driver.sh [parallel=2]
B=/home/test1/adna_clinical/revision_tracks/B; cd $B; P=${1:-2}
xargs -P $P -I{} bash -c "$B/scripts/B2_pipeline.sh {} pull > $B/logs/b2_pull_{}.log 2>&1 || echo 'PULL_FAIL {}'" < meta/primary24.txt
echo "B2_PULL_PHASE_DONE $(date -Is)"
xargs -P $P -I{} bash -c "$B/scripts/B2_pipeline.sh {} > $B/logs/b2_{}.log 2>&1 && echo 'OK {}' || echo 'FAIL {}'" < meta/primary24.txt
echo "B2_DRIVER_DONE $(date -Is)"
