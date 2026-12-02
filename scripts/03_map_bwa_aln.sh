#!/usr/bin/env bash
# Map a single-end / collapsed ancient-DNA FASTQ with the nf-core/eager-style BWA aln settings.
#   bwa aln -l 1024 -n 0.01 -o 2   (seeding disabled - Schubert et al. 2012; -n 0.01 tolerates deamination mismatches)
#   Same family of settings as the cohort studies (Maya 2025: -l 16500 -n 0.01 -o 2; Moreno-Mayar 2018: seeding disabled).
# Usage: 03_map_bwa_aln.sh <sample> <fastq.gz> <ref.fa> <ref_label> <outdir> [threads]
set -euo pipefail
S=$1; FQ=$2; REF=$3; LAB=$4; OUT=$5; T=${6:-8}
mkdir -p "$OUT"
P="$OUT/${S}.${LAB}"
bwa aln -t "$T" -l 1024 -n 0.01 -o 2 "$REF" "$FQ" > "$P.sai" 2> "$P.aln.log"
bwa samse -r "@RG\tID:${S}\tSM:${S}\tLB:${S}\tPL:ILLUMINA" "$REF" "$P.sai" "$FQ" 2> "$P.samse.log" \
  | samtools sort -@ 2 -o "$P.bam" -
samtools index "$P.bam"
rm -f "$P.sai"
samtools flagstat "$P.bam" > "$P.flagstat"
