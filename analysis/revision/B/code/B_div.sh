#!/usr/bin/env bash
# Run B_join_div.py for each listed library whose output is missing (outputs are written .partial -> renamed).
# Usage: B_div.sh <outdir> <refs,comma> <arr_dir> <extra_arr_dir|-> <parallel> <lib> [lib...]
set -uo pipefail
B=/home/test1/adna_clinical/revision_tracks/B; PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python
OUTD=$1; REFS=$2; A=$3; A2=$4; P=$5; shift 5; mkdir -p $OUTD
[ "$A2" = - ] && A2=$A
export B PY OUTD REFS A A2
printf '%s\n' "$@" | xargs -P $P -I{} bash -c '[ -s $OUTD/{}.tsv ] || $PY -I -B $B/scripts/B_join_div.py $A {} $REFS $OUTD/{}.tsv $A2 || echo "DIV_FAIL {}"'
echo "DIV_DONE $OUTD $(date -Is)"
