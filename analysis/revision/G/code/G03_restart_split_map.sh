#!/usr/bin/env bash
# Restart (5 Dec 2026) after the session exit killed G01/G02: redo the chunk split from scratch (the first attempt
# stopped inside chunk c027), then run the unmodified run_full.py with seed 1024 (as G02). One I/O slot for both.
set -euo pipefail
G=/home/test1/adna_clinical/revision_tracks/G
[ -e $G/root/full/done/Enoque65.trim.done ] || $G/scripts/G01_split_chunks.sh
echo "split finished $(date -Is): $(ls $G/root/full/chunks/Enoque65 | wc -l) chunks"
CORES=${CORES:-160} bash $G/scripts/G02_map_lift.sh
echo "MAP_LIFT_FINISHED $(date -Is)"
