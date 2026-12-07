#!/usr/bin/env bash
# Real libraries with the CN1-specific defer BEDs (self-built chains), all 24, smallest CN1 BAM first, after the BEDs exist.
E=/home/test1/adna_clinical/revision_tracks/E; C=/home/test1/adna_clinical/leviosam2_experiments/chains_full
F=/home/test1/adna_clinical/leviosam2_experiments/full/bams
until [ -s $E/defer/cn1-hs37d5.selfbuilt.cn1_defer_target.bed ] && [ -s $E/defer/cn1-grch38.selfbuilt.cn1_defer_target.bed ]; do
  grep -q "DEFER_FAILED\|GENMAP_FAILED" /home/test1/adna_clinical/revision_tracks/_logs/E-stage2.log 2>/dev/null && { echo "no defer BEDs"; exit 1; }
  sleep 120; done
LIBS=$(for s in $(ls $F | grep -v -E "^Brazil(2|12)$"); do echo "$(stat -c %s $F/$s/$s.cn1.bam) $s"; done | sort -n | awk '{print $2}' | tr '\n' ',')
for s in ${LIBS//,/ }; do
  $E/scripts/E_real_driver.sh cn1d_to_hs37d5:hs37d5:$C/cn1-hs37d5.selfbuilt:$E/defer/cn1-hs37d5.selfbuilt.cn1_defer_target.bed $s
  $E/scripts/E_real_driver.sh cn1d_to_grch38:grch38:$C/cn1-grch38.selfbuilt:$E/defer/cn1-grch38.selfbuilt.cn1_defer_target.bed $s
done
echo QUEUE2_DONE
