#!/usr/bin/env bash
# B2 per primary library: pull the reads confident in all four original references from the full-run trimmed FASTQ,
# map them to YAO and HG002 with the full-run settings. Each step holds one io slot. Usage: B2_pipeline.sh <sample> [pull]
# (5 Dec restart: optional 'pull' mode stops after step 1; mapping uses 10 chunks x 4 threads instead of 5 x 8,
#  same 40 threads, more parallel samse; per-read alignments do not depend on chunking for MAPQ>=25 reads)
set -euo pipefail
S=$1; B=/home/test1/adna_clinical/revision_tracks/B; E=/home/test1/.claude-science/conda/envs/leviosam/bin
SLOT=/home/test1/adna_clinical/revision_tracks/io_slot.sh; W=$B/work/b2; BAM=$B/work/bams/$S; mkdir -p $W $BAM
[ -s $W/$S.shared4.fq.gz.done ] || $SLOT $E/python -I $B/scripts/B2_pull_reads.py $B/work/arr $S /home/test1/adna_clinical/leviosam2_experiments/full/trim/$S.trim.fq.gz $W/$S.shared4.fq.gz
[ "${2:-}" = pull ] && { echo "B2_PULLED $S $(date -Is)"; exit 0; }
for R in hg002 yao; do
  while [ ! -e $B/refs/$R/INDEX_DONE ]; do sleep 120; done
  [ -s $BAM/$S.$R.input ] || $SLOT $B/scripts/B_map.sh $S $W/$S.shared4.fq.gz $R $BAM 10 4
done
echo "B2_DONE $S $(date -Is)"
