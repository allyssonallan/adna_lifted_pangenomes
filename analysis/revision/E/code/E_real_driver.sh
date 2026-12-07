#!/usr/bin/env bash
# Real-library lifts, one library at a time, each in an io_slot (40 threads). Usage: E_real_driver.sh <arm_spec> [libs]
#   arm_spec = label:target:chainprefix:defer_bed
set -uo pipefail
E=/home/test1/adna_clinical/revision_tracks/E; IO=/home/test1/adna_clinical/revision_tracks/io_slot.sh
X=/home/test1/adna_clinical/leviosam2_experiments
declare -A REF=([hs37d5]=$X/refs/hs37d5/hs37d5.fa [grch38]=$X/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna)
IFS=: read lab tg cp bed <<< "$1"
LIBS=${2:-$(ls $X/full/bams | grep -v -E "^Brazil(2|12)$" | tr '\n' ',')}
for S in ${LIBS//,/ }; do
  [ -s $E/real/arr/$S.$lab.npz ] && continue
  $IO $E/scripts/E_real_lift.sh $S $lab $cp.clft ${REF[$tg]} $cp.commit_source.bed $bed 40 || echo FAILED $S $lab
done
echo DRIVER_DONE $lab
