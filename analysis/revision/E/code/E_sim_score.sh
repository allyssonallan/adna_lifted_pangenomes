#!/usr/bin/env bash
# Extract placements from every arm BAM of one profile (io_slot) and score. Usage: E_sim_score.sh <profile>
set -euo pipefail
p=$1; E=/home/test1/adna_clinical/revision_tracks/E; cd $E; PY=/home/test1/.claude-science/conda/envs/leviosam/bin/python3
S=cn1sim_$p; B=sim/bams/$S; W=sim/score/$p; N=$(( $(zcat sim/fastq/cn1sim.$p.truth.tsv.gz | wc -l) - 1 ))
ex() { [ -s $W/arm_$2.npz ] || $PY scripts/E_bam_extract.py $1 $N $W/arm_$2.npz; }
export -f ex 2>/dev/null || true
jobs=""
for r in cn1 hs37d5 grch38; do a=$r; [ $r != cn1 ] && a=direct_$r; jobs="$jobs $B/$S.$r.bam:$a"; done
for f in $B/$S.*_to_*-final.bam; do a=$(basename $f -final.bam); a=${a#$S.}; jobs="$jobs $f:$a"; done
for j in $jobs; do ( ex ${j%%:*} ${j##*:} ) & done; wait
$PY scripts/E_score.py $p sim/fastq/cn1sim.$p.truth.tsv.gz $W $W/score
echo SCORE_DONE $p
