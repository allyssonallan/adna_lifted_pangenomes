#!/usr/bin/env bash
# Post-mapping steps (5 Dec restart), restart-safe (every step skips finished outputs).
#   B_post.sh b2 : wait for the B2 driver; extract per-read records of the YAO/HG002 BAMs of the 24 primary libraries
#                  (work/arr6); six-reference divergence -> work/div6/<lib>.tsv; summarize.
#   B_post.sh b1 : wait for the B1 driver; extract six references for every B1 library that finished (work/arr_b1);
#                  four-reference divergence -> work/div4_b1, six-reference -> work/div6; summarize.
set -uo pipefail
B=/home/test1/adna_clinical/revision_tracks/B; cd $B
PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python; SLOT=/home/test1/adna_clinical/revision_tracks/io_slot.sh
L=/home/test1/adna_clinical/revision_tracks/_logs
R4=hs37d5,grch38,chm13,cn1; R6=hs37d5,grch38,chm13,cn1,yao,hg002
need() { local d=$1 libs=$2 arms=$3 n=0; for s in ${libs//,/ }; do for a in ${arms//,/ }; do for g in 0 1 2 3 4 5; do [ -s $d/$s.$a.$g.npz ] || n=$((n+1)); done; done; done; echo $n; }
case $1 in
b2)
  until grep -q B2_DRIVER_DONE $L/B-b2.log 2>/dev/null; do sleep 120; done
  libs=$(for s in $(cat meta/primary24.txt); do [ -s work/bams/$s/$s.yao.input ] && [ -s work/bams/$s/$s.hg002.input ] && echo $s; done | paste -sd,)
  echo "B2 libraries mapped to both new references: $(echo $libs | tr ',' '\n' | grep -c .)"
  [ "$(need work/arr6 $libs yao,hg002)" -gt 0 ] && $SLOT $PY -I -B scripts/B_extract.py $B/work/bams work/arr6 20 $libs yao,hg002
  echo "missing arr6 tasks: $(need work/arr6 $libs yao,hg002)"
  scripts/B_div.sh work/div6 $R6 work/arr work/arr6 3 ${libs//,/ }
  ;;
b1)
  until grep -q B1_DRIVER_DONE $L/B-b1.log 2>/dev/null; do sleep 120; done
  libs=$(for s in $(cut -f1 B_manifest.tsv | sed 1d); do grep -q "B1_DONE $s" logs/b1_$s.log 2>/dev/null && echo $s; done | paste -sd,)
  echo "B1 libraries mapped to all six references: $(echo $libs | tr ',' '\n' | grep -c .)"
  [ "$(need work/arr_b1 $libs ${R6})" -gt 0 ] && $SLOT $PY -I -B scripts/B_extract.py $B/work/bams work/arr_b1 20 $libs $R6
  echo "missing arr_b1 tasks: $(need work/arr_b1 $libs $R6)"
  scripts/B_div.sh work/div4_b1 $R4 work/arr_b1 - 3 ${libs//,/ }
  scripts/B_div.sh work/div6 $R6 work/arr_b1 - 3 ${libs//,/ }
  ;;
esac
# summary and plot need scipy/matplotlib (not in the leviosam env): conda env 'python'
PYS=/home/test1/.claude-science/conda/envs/python/bin/python
$PYS -I -B scripts/B_summarize.py && $PYS -I -B scripts/B_plot.py && echo "POST_$1_DONE $(date -Is)"
