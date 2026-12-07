#!/usr/bin/env bash
# Map one simulated FASTQ to one reference exactly as analysis/simulation/sim/05_map_arms.py did
# (1.5 M-read chunks, bwa aln -l 32 -n 0.01 -o 2 + samse with the same @RG, samtools sort, merge, index, flagstat).
# Chunking is kept identical so that samse's random choice among equal hits (MAPQ 0) reproduces the original run.
# Usage: C01_map_sim.sh <sample> <fastq.gz> <ref_label> <outdir> [parallel_chunks=5]
set -euo pipefail
S=$1; FQ=$2; REF=$3; OUT=$4; P=${5:-5}
E=/home/test1/.claude-science/conda/envs/leviosam/bin; export PATH=$E:$PATH
R=/home/test1/adna_clinical/leviosam2_experiments/refs
declare -A REFS=([hs37d5]=$R/hs37d5/hs37d5.fa [grch38]=$R/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
                 [chm13]=$R/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa [cn1]=$R/cn1/CN1v1.0.1_maskedY_rCRS.fa)
FA=${REFS[$REF]}
BD=$OUT/bams/$S; CD=/home/test1/adna_clinical/revision_tracks/C/tmp/chunks/$S; TB=/home/test1/adna_clinical/revision_tracks/C/tmp/chunkbam/$S.$REF
O=$BD/$S.$REF.bam
[ -s $O.bai ] && [ -s ${O%.bam}.flagstat ] && { echo "exists $O"; exit 0; }
rm -rf $TB   # restart: partial chunk BAMs of an interrupted run are discarded
mkdir -p $BD $CD $TB
OP=$BD/$S.$REF.partial.bam
if [ ! -f $CD/.done ]; then
  rm -f $CD/c*.fq.gz
  zcat $FQ | split -l $((1500000*4)) -d -a 3 --filter='bgzip -@2 > $FILE.fq.gz' - $CD/c && touch $CD/.done
fi
RG="@RG\tID:${S}\tSM:${S}\tLB:${S}\tPL:ILLUMINA"
ls $CD/c*.fq.gz | xargs -P $P -I{} bash -c 'c=$(basename {}); p='$TB'/$c; '$E'/bwa aln -t 8 -l 32 -n 0.01 -o 2 '$FA' {} > $p.sai 2>> $p.aln.log && '$E'/bwa samse -r "'"$RG"'" '$FA' $p.sai {} 2>> $p.aln.log | '$E'/samtools sort -@ 2 -m 1500M -o $p.bam - && rm -f $p.sai'
# restart-safe: merge/index/flagstat on .partial names, renamed at the end (the .bai last, it marks completion)
samtools merge -f -@ 8 -o $OP $TB/c*.bam
samtools quickcheck $OP
samtools index -@ 8 $OP
samtools flagstat -@ 8 $OP > ${OP%.bam}.flagstat
mv ${OP%.bam}.flagstat ${O%.bam}.flagstat; mv $OP $O; mv $OP.bai $O.bai
rm -rf $TB
echo "done $O"
