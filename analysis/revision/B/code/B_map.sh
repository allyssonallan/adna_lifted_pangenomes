#!/usr/bin/env bash
# Map one FASTQ to one reference with the full-run settings (scripts/run_full.py of the repository):
#   bwa aln -l 32 -n 0.01 -o 2 ; bwa samse ; samtools sort ; index ; flagstat
# The FASTQ is split into <n> chunks mapped concurrently (samse is single-threaded), then merged.
# Must be called inside io_slot.sh. Usage: B_map.sh <sample> <fq.gz> <ref_label> <outdir> [nchunks=5] [threads_per_chunk=8]
set -euo pipefail
S=$1; FQ=$2; LAB=$3; OUT=$4; N=${5:-5}; T=${6:-8}
E=/home/test1/.claude-science/conda/envs/leviosam/bin
declare -A REF=(
 [hs37d5]=/home/test1/adna_clinical/leviosam2_experiments/refs/hs37d5/hs37d5.fa
 [grch38]=/home/test1/adna_clinical/leviosam2_experiments/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
 [chm13]=/home/test1/adna_clinical/leviosam2_experiments/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa
 [cn1]=/home/test1/adna_clinical/leviosam2_experiments/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa
 [yao]=/home/test1/adna_clinical/revision_tracks/B/refs/yao/T2T-YAO-hp.v1.1_maskedY_rCRS.fa
 [hg002]=/home/test1/adna_clinical/revision_tracks/B/refs/hg002/hg002v1.1_maskedY_rCRS.fa )
R=${REF[$LAB]}
mkdir -p "$OUT"; TMP="$OUT/tmp_${S}_${LAB}"; rm -rf "$TMP"; mkdir -p "$TMP"
nreads=$(( $($E/pigz -dc -p 4 "$FQ" | wc -l) / 4 ))
per=$(( (nreads + N - 1) / N )); [ "$per" -lt 1 ] && per=1
$E/pigz -dc -p 4 "$FQ" | split -l $((4 * per)) -d -a 2 --additional-suffix=.fq - "$TMP/c"
RG="@RG\tID:${S}\tSM:${S}\tLB:${S}\tPL:ILLUMINA"
for c in "$TMP"/c*.fq; do
  ( $E/bwa aln -t "$T" -l 32 -n 0.01 -o 2 "$R" "$c" > "$c.sai" 2> "$c.aln.log" &&
    $E/bwa samse -r "$RG" "$R" "$c.sai" "$c" 2>> "$c.aln.log" | $E/samtools sort -@ 2 -m 1500M -o "$c.bam" - && rm -f "$c.sai" "$c" ) &
done
wait
for c in "$TMP"/c*.bam; do $E/samtools quickcheck "$c"; done
$E/samtools merge -f -@ 8 -o "$OUT/${S}.${LAB}.bam" "$TMP"/c*.bam
$E/samtools index -@ 8 "$OUT/${S}.${LAB}.bam"
$E/samtools flagstat -@ 8 "$OUT/${S}.${LAB}.bam" > "$OUT/${S}.${LAB}.flagstat"
$E/samtools quickcheck "$OUT/${S}.${LAB}.bam"
echo "input_reads=$nreads" > "$OUT/${S}.${LAB}.input"
rm -rf "$TMP"
echo "MAP_DONE $S $LAB $nreads $(date -Is)"
