#!/usr/bin/env bash
# Early check of one finished B1 library (same commands B_post.sh b1 runs; its outputs are reused/skipped there).
set -euo pipefail
B=/home/test1/adna_clinical/revision_tracks/B; cd $B; L=$1
PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python; SLOT=/home/test1/adna_clinical/revision_tracks/io_slot.sh
$SLOT $PY -I -B scripts/B_extract.py $B/work/bams work/arr_b1 12 $L hs37d5,grch38,chm13,cn1,yao,hg002
scripts/B_div.sh work/div4_b1 hs37d5,grch38,chm13,cn1 work/arr_b1 - 1 $L
scripts/B_div.sh work/div6 hs37d5,grch38,chm13,cn1,yao,hg002 work/arr_b1 - 1 $L
