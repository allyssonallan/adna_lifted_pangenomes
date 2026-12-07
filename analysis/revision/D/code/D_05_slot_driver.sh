#!/usr/bin/env bash
# Runs inside ONE io_slot: every calling BAM read once (pileup), then region queries for the T15 read fate.
set -uo pipefail
D=/home/test1/adna_clinical/revision_tracks/D; PY=/home/test1/miniconda3/envs/cnv/bin/python
LIBS=$(ls /home/test1/adna_clinical/leviosam2_experiments/full/bams)
echo "$(date -Is) pileup start"
$PY $D/scripts/D_04_pileup.py hs37d5_direct,hs37d5_from_chm13,hs37d5_from_cn1,grch38_direct,grch38_from_chm13,grch38_from_cn1,chm13_direct,cn1_direct 16 $LIBS
echo "$(date -Is) pileup done rc=$?"
until [ -s $D/D_t15_discordance_profile.tsv ]; do sleep 30; done
$PY $D/scripts/D_07_t15_readfate.py 16 hs37d5_direct__vs__hs37d5_from_chm13 hs37d5_direct__vs__hs37d5_from_cn1 grch38_direct__vs__grch38_from_chm13 grch38_direct__vs__grch38_from_cn1
echo "$(date -Is) readfate done rc=$?"; echo DRIVER_CLEAN_END
