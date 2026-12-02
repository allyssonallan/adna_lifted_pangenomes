#!/usr/bin/env bash
# CN1 arm for one sample: bwa aln -> CN1 v1.0.1 (maskedY, rCRS), then levioSAM2 lift CN1 -> hs37d5 and CN1 -> GRCh38
# with the self-built netted chains. Direct hs37d5 / GRCh38 BAMs are linked from bams/<sample>/ for comparison.
# Requires 06_prepare_cn1.sh. Usage: 07_run_cn1_arm.sh <sample> [threads] [mapq_commit]
set -euo pipefail
cd "$(dirname "$0")/.."
S=$1; T=${2:-8}; MQ=${3:-25}
O=bams_cn1/$S; mkdir -p "$O"
CN1=refs/cn1/CN1v1.0.1_maskedY_rCRS.fa
H37=refs/hs37d5/hs37d5.fa
H38=refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
for r in hs37d5 grch38; do for e in bam bam.bai; do
  [ -e "$O/$S.$r.$e" ] || ln -s "$(readlink -f bams/$S/$S.$r.$e)" "$O/$S.$r.$e"; done; done
[ -s "$O/$S.cn1.flagstat" ] || scripts/03_map_bwa_aln.sh "$S" "fastq_subsets/$S.sub.fastq.gz" "$CN1" cn1 "$O" "$T"
SRC=cn1 scripts/04_leviosam2_adna.sh "$S" "$O/$S.cn1.bam" chains/cn1-hs37d5.selfbuilt.clft "$H37" hs37d5 \
  chains/cn1-hs37d5.selfbuilt.commit_source.bed chains/cn1-hs37d5.selfbuilt.defer_target.bed "$O" "$MQ" 5 "$T"
SRC=cn1 scripts/04_leviosam2_adna.sh "$S" "$O/$S.cn1.bam" chains/cn1-grch38.selfbuilt.clft "$H38" grch38 \
  chains/cn1-grch38.selfbuilt.commit_source.bed chains/cn1-grch38.selfbuilt.defer_target.bed "$O" "$MQ" 5 "$T"
echo "$S cn1 arm done: $(grep -m1 'mapped (' $O/$S.cn1.flagstat)"
