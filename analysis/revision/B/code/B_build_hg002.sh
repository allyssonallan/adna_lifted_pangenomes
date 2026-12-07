#!/usr/bin/env bash
set -euo pipefail
cd /home/test1/adna_clinical/revision_tracks/B/refs
E=/home/test1/.claude-science/conda/envs/leviosam/bin
M=$(python3 -c "print(','.join([f'chr{i}_MATERNAL=chr{i}' for i in range(1,23)]+['chrX_MATERNAL=chrX','chrY_PATERNAL=chrY']))")
$E/python -I ../scripts/B_build_ref.py ../downloads/refs_raw/hg002/hg002v1.1.mat_Y_EBV_MT.fasta.gz hg002/hg002v1.1_maskedY_rCRS.fa "$M" hg002/hg002v1.1_chrY_PAR.derived.bed 2> hg002/build_masked.log
$E/samtools faidx hg002/hg002v1.1_maskedY_rCRS.fa
cd hg002 && $E/bwa index hg002v1.1_maskedY_rCRS.fa > bwa_index.log 2>&1
touch /home/test1/adna_clinical/revision_tracks/B/refs/hg002/INDEX_DONE; echo "BUILD_HG002_DONE $(date -Is)"
