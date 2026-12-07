#!/usr/bin/env bash
# Unmodified levioSAM2 (upstream workflow/leviosam2.py, commit ce406a1, with leviosam2 0.5.0) on one simulated read set:
#  1. bwa mem (defaults) of the reads to hs37d5, CHM13 and CN1;
#  2. leviosam2.py -s ilmn_se -a bwamem --use_preset (= -G 0, mapq:30, aln_score:100, hdist:5) with the same
#     commit-source / defer-target BEDs as the project; deferred reads re-aligned with bwa mem by the workflow.
# Usage: C07_upstream.sh <sample> <fastq.gz> [threads=40]
set -euo pipefail
S=$1; FQ=$2; T=${3:-40}
E=/home/test1/.claude-science/conda/envs/leviosam/bin; export PATH=$E:$PATH
C=/home/test1/adna_clinical/revision_tracks/C; R=/home/test1/adna_clinical/leviosam2_experiments/refs
CF=/home/test1/adna_clinical/leviosam2_experiments/chains_full
declare -A FA=([hs37d5]=$R/hs37d5/hs37d5.fa [chm13]=$R/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa [cn1]=$R/cn1/CN1v1.0.1_maskedY_rCRS.fa)
declare -A CH=([chm13]=$CF/chm13v2-hs37d5 [cn1]=$CF/cn1-hs37d5.selfbuilt)
B=$C/sim/bams/$S; U=$B/upstream; mkdir -p $U
RG="@RG\tID:${S}\tSM:${S}\tLB:${S}\tPL:ILLUMINA"
for ref in hs37d5 chm13 cn1; do
  O=$B/$S.$ref.bwamem.bam
  [ -s $O.bai ] && continue
  # restart-safe: sorted/indexed as .partial, renamed (.bai last)
  bwa mem -t $T -R "$RG" ${FA[$ref]} $FQ 2> $B/$S.$ref.bwamem.log | samtools sort -@ 8 -m 2G -o ${O%.bam}.partial.bam - && samtools index ${O%.bam}.partial.bam
  mv ${O%.bam}.partial.bam $O; mv ${O%.bam}.partial.bam.bai $O.bai
done
for src in chm13 cn1; do
  P=$U/$S.${src}_to_hs37d5.upstream
  [ -s $P-final.bam.bai ] && [ -s $P.run_merge_and_index.complete.json ] && [ -s $P.split_counts.tsv ] && continue
  rm -f $P.*.complete.json $P-*.bam $P-*.bai $P-deferred.fq.gz   # restart: redo an interrupted workflow from the start
  python $C/scripts/upstream_leviosam2/leviosam2.py -s ilmn_se -a bwamem --use_preset -t $T \
     -i $B/$S.$src.bwamem.bam -o $P -C ${CH[$src]}.clft -f ${FA[hs37d5]} -fi ${FA[hs37d5]} \
     --lift_bed_commit_source ${CH[$src]}.commit_source.bed --lift_bed_defer_target ${CH[$src]}.defer_target.bed \
     --read_group "$RG" --keep_tmp_files > $P.workflow.log 2>&1
  for f in committed deferred; do echo -e "$f\t$(samtools view -c $P-$f.bam)"; done > $P.split_counts.partial && mv $P.split_counts.partial $P.split_counts.tsv
  rm -f $P-deferred.fq.gz $P-committed.bam
done
echo done $S
