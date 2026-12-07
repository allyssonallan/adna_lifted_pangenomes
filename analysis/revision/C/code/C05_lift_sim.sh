#!/usr/bin/env bash
# Lifts on one simulated read set (run under io_slot):
#  (a) the project wrapper scripts/04_leviosam2_adna.sh UNCHANGED (mapq:25 + hdist:5, -G 0, commit-source and
#      defer-target BEDs, deferred reads from the direct target BAM) -> <S>.<src>_to_<tgt>-final.bam
#  (b) the same `leviosam2 lift` WITHOUT split rules or BEDs (-m -f -G 0) -> <S>.<src>_to_<tgt>.nosplit.bam: every
#      read's lifted record with its pre-lift MAPQ and recomputed NM/MD, used to apply any commit rule afterwards.
# Usage: C05_lift_sim.sh <sample> <src> <tgt> [threads=40] [what=both|wrapper|nosplit]
set -euo pipefail
S=$1; SRC=$2; TGT=$3; T=${4:-40}; WHAT=${5:-both}
E=/home/test1/.claude-science/conda/envs/leviosam/bin; export PATH=$E:$PATH
C=/home/test1/adna_clinical/revision_tracks/C; R=/home/test1/adna_clinical/leviosam2_experiments/refs
CF=/home/test1/adna_clinical/leviosam2_experiments/chains_full
WRAP=/home/test1/adna_clinical/adna_lifted_pangenomes/scripts/04_leviosam2_adna.sh
declare -A FA=([hs37d5]=$R/hs37d5/hs37d5.fa [grch38]=$R/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna)
declare -A CH=([chm13_hs37d5]=$CF/chm13v2-hs37d5 [chm13_grch38]=$CF/chm13v2-grch38 [cn1_hs37d5]=$CF/cn1-hs37d5.selfbuilt
               [cn1_grch38]=$CF/cn1-grch38.selfbuilt [grch38_hs37d5]=$C/chains/grch38-hs37d5.ucsc [hs37d5_grch38]=$C/chains/hs37d5-grch38.ucsc)
P=${CH[${SRC}_${TGT}]}; B=$C/sim/bams/$S
W=$B/$S.${SRC}_to_${TGT}
# wrapper (repository script, not modified): complete only when its last outputs (.bai, split_counts) exist
if [ "$WHAT" != "nosplit" ] && ! { [ -s $W-final.bam.bai ] && [ -s $W.split_counts.tsv ] && samtools quickcheck $W-final.bam; }; then
  rm -f $W-final.bam $W-final.bam.bai $W.split_counts.tsv
  SRC=$SRC SEED=32 $WRAP $S $B/$S.$SRC.bam $P.clft ${FA[$TGT]} $TGT $P.commit_source.bed $P.defer_target.bed $B 25 5 $T
  rm -f $W-committed-sorted.bam $W-deferred-realigned.bam $W-deferred.bam   # wrapper intermediates (8 M-read BAMs)
fi
if [ "$WHAT" != "wrapper" ] && [ ! -s $B/$S.${SRC}_to_${TGT}.nosplit.bam.bai ]; then
  O=$C/tmp/C_nosplit.$S.${SRC}_to_${TGT}
  leviosam2 lift -C $P.clft -a $B/$S.$SRC.bam -p $O -O bam -t $T -m -f ${FA[$TGT]} -G 0 > $B/$S.${SRC}_to_${TGT}.nosplit.lift.log 2>&1
  N=$B/$S.${SRC}_to_${TGT}.nosplit   # restart-safe: sorted/indexed as .partial, renamed (.bai last)
  samtools sort -@ 16 -m 2G -o $N.partial.bam $O.bam && samtools index -@ 8 $N.partial.bam
  mv $N.partial.bam $N.bam; mv $N.partial.bam.bai $N.bam.bai
  rm -f $O.bam $O-*.bam
fi
echo done $S $SRC $TGT
