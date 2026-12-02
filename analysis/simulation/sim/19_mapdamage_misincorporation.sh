#!/usr/bin/env bash
# Regenerate the mapDamage misincorporation.txt of a project library (the project QC kept only the plot and the MCMC
# summary). Same recipe as 16_adna_qc.sh steps 1 and 4: MAPQ>=25 primary reads of the CN1 BAM -> samtools markdup -r -s
# -> subsample to <= 1 M reads (seed 3) -> mapDamage --merge-reference-sequences --no-stats.
# Usage: 19_mapdamage_misincorporation.sh <library> <outdir>
set -euo pipefail
S=$1; O=$2/$S
R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}; REF=$R/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa
T=/dev/shm/md_$S; mkdir -p $T $2
samtools view -@6 -u -F 0x904 -q 25 $R/full/bams/$S/$S.cn1.bam | samtools markdup -@4 -r -s - $T/dedup.bam 2> $T/markdup.txt
N=$(samtools view -c $T/dedup.bam)
F1=$(python3 -c "print(min(0.999, 1e6/max(1,$N)))")
samtools view -@4 -b --subsample $F1 --subsample-seed 3 -o $T/md_sub.bam $T/dedup.bam
mapDamage -i $T/md_sub.bam -r $REF -d $O --merge-reference-sequences --no-stats > $2/$S.mapdamage.log 2>&1
echo "$S dedup_reads $N subsample_fraction $F1"
ls $O
