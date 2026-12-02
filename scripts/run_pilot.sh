#!/usr/bin/env bash
# Run all five arms for one subset sample. Requires 01_prepare_refs.sh and 02_prepare_chains.sh to have run.
# Usage: [CHM=<chm13.fa>] [OUTROOT=bams] run_pilot.sh <sample> [threads] [mapq_commit]
set -euo pipefail
cd "$(dirname "$0")/.."
S=$1; T=${2:-8}; MQ=${3:-25}
FQ=fastq_subsets/${S}.sub.fastq.gz
O=${OUTROOT:-bams}/$S
H37=refs/hs37d5/hs37d5.fa
H38=refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
CHM=${CHM:-refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa}   # primary: chrY PARs hard-masked, rCRS chrM
scripts/03_map_bwa_aln.sh "$S" "$FQ" "$H37" hs37d5 "$O" "$T"
scripts/03_map_bwa_aln.sh "$S" "$FQ" "$H38" grch38 "$O" "$T"
scripts/03_map_bwa_aln.sh "$S" "$FQ" "$CHM" chm13  "$O" "$T"
scripts/04_leviosam2_adna.sh "$S" "$O/$S.chm13.bam" chains/chm13v2-hs37d5.clft "$H37" hs37d5 \
  chains/chm13v2-hs37d5.commit_source.bed chains/chm13v2-hs37d5.defer_target.bed "$O" "$MQ" 5 "$T"
scripts/04_leviosam2_adna.sh "$S" "$O/$S.chm13.bam" chains/chm13v2-grch38.clft "$H38" grch38 \
  chains/chm13v2-grch38.commit_source.bed chains/chm13v2-grch38.defer_target.bed "$O" "$MQ" 5 "$T"
echo "$S done"
