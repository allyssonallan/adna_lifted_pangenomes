#!/usr/bin/env bash
# Step 2: map 121-bp hs37d5 flanks of the 1240K autosomal SNPs to GRCh38, CHM13 and CN1 (bwa mem 0.7.17, 48 threads).
set -euo pipefail
D=/home/test1/adna_clinical/revision_tracks/D; R=/home/test1/adna_clinical/leviosam2_experiments/refs
declare -A REF=( [grch38]=$R/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
                 [chm13]=$R/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa
                 [cn1]=$R/cn1/CN1v1.0.1_maskedY_rCRS.fa )
for t in grch38 chm13 cn1; do
  echo "$(date -Is) start $t"
  bwa mem -t 48 -v 1 ${REF[$t]} $D/work/flanks.fa | samtools view -h -F 0x900 -o $D/work/flanks.$t.sam -
  echo "$(date -Is) done $t"
done
