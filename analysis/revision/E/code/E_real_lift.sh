#!/usr/bin/env bash
# Lift one real library's CN1 BAM with leviosam2 (project commit rules) into E/tmp (pool; /dev/shm is wiped by systemd-logind at logout) and extract per-read arrays
# (committed/deferred BAMs are temporary, deleted after extraction; no final BAM is kept). Final record of a deferred read = its direct-target record (the project
# wrapper takes it from the direct BAM), so only committed records and deferred read names are kept.
# Usage (run under io_slot): E_real_lift.sh <lib> <arm_label> <clft> <target.fa> <commit_source.bed> <defer.bed> <threads>
set -euo pipefail
S=$1; A=$2; CLFT=$3; TREF=$4; RBED=$5; DBED=$6; TH=$7
E=/home/test1/adna_clinical/revision_tracks/E; F=/home/test1/adna_clinical/leviosam2_experiments/full/bams
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
OUT=$E/real/arr/$S.$A.npz; [ -s $OUT ] && { echo exists $OUT; exit 0; }
T=$E/tmp/E_lift/$S.$A; rm -rf $T; mkdir -p $T
/usr/bin/time -v leviosam2 lift -C $CLFT -a $F/$S/$S.cn1.bam -p $T/l -O bam -t $TH -m -f $TREF -G 0 \
  -S mapq:25 -S hdist:5 -r $RBED -D $DBED > $E/real/logs/$S.$A.lift.log 2>&1
python3 $E/scripts/E_real_extract.py $T/l-committed.bam $T/l-deferred.bam $E/real/arr/$S.$A.partial.npz >> $E/real/logs/$S.$A.lift.log 2>&1
mv $E/real/arr/$S.$A.partial.npz $OUT
rm -rf $T
echo done $S $A
