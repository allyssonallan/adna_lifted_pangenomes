#!/usr/bin/env bash
# bwa index (bwa 0.7.18, default bwtsw for >2 Gb) of a finished reference FASTA, restart-safe:
# the index is written under the prefix <fa>.idxpartial and renamed to <fa>.{amb,ann,bwt,pac,sa} only when complete;
# then refs/<label>/INDEX_DONE is created. Usage: B_index_ref.sh <yao|hg002>
set -euo pipefail
B=/home/test1/adna_clinical/revision_tracks/B; E=/home/test1/.claude-science/conda/envs/leviosam/bin
case $1 in yao) FA=$B/refs/yao/T2T-YAO-hp.v1.1_maskedY_rCRS.fa ;; hg002) FA=$B/refs/hg002/hg002v1.1_maskedY_rCRS.fa ;; *) exit 2 ;; esac
D=$(dirname $FA)
[ -e $D/INDEX_DONE ] && { echo "already indexed"; exit 0; }
rm -f $FA.amb $FA.ann $FA.bwt $FA.pac $FA.sa $FA.idxpartial.*
$E/bwa index -p $FA.idxpartial $FA > $D/bwa_index.log 2>&1
for s in amb ann bwt pac sa; do mv $FA.idxpartial.$s $FA.$s; done
touch $D/INDEX_DONE; echo "INDEX_DONE $1 $(date -Is)"
