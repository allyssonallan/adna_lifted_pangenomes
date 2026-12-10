#!/usr/bin/env bash
# Decompress, verify and index the three references used in the leviosam2 aDNA experiments.
#   hs37d5          : GRCh37 + rCRS MT + EBV + hs37d5 decoy (1000 Genomes phase 2). What the cohort studies used
#                     (Maya 2025: hs37d5; Moreno-Mayar 2018 Science: build 37; Lindo 2016: hg19) and the nf-core/eager
#                     human pop-gen tutorial default. lh3 (2017) recommends hs37-1kg or hs37d5 for GRCh37.
#   GRCh38 no-alt   : NCBI analysis set (no ALT contigs, chrY PARs + duplicated centromeric arrays hard-masked, rCRS, EBV).
#                     Heng Li's recommended GRCh38 build.
#   CHM13v2.0 (an.) : T2T-CHM13v2.0 analysis set (chrY PARs hard-masked). Source genome of the leviosam2 chains.
set -euo pipefail
cd "$(dirname "$0")/../refs"

# --- integrity: NCBI md5 for GRCh38 files, gzip test for the rest
cd grch38_noalt
for pair in "GRCh38_no_alt_analysis_set.fna.gz:no_alt_analysis_set.fna.gz" "bwa_index.tar.gz:no_alt_analysis_set.fna.bwa_index.tar.gz"; do
  f=${pair%%:*}; key=${pair##*:}
  exp=$(grep -E "${key}\$" md5checksums.txt | awk '{print $1}')
  obs=$(md5sum "$f" | awk '{print $1}')
  echo "$f expected=$exp observed=$obs"
  [ "$exp" = "$obs" ]
done
cd ..
awk -F '\t' '$2 == "refs/hs37d5/hs37d5.fa.gz" {print $4 "  hs37d5/hs37d5.fa.gz"}' ../config/references.tsv | md5sum -c -
gzip -t chm13v2/chm13v2.0.fa.gz
echo "gzip OK: hs37d5, chm13v2.0"

# --- decompress + faidx
[ -s hs37d5/hs37d5.fa ] || { pigz -dc hs37d5/hs37d5.fa.gz > hs37d5/hs37d5.fa.tmp && mv hs37d5/hs37d5.fa.tmp hs37d5/hs37d5.fa; }
[ -s chm13v2/chm13v2.0.fa ] || pigz -dc chm13v2/chm13v2.0.fa.gz > chm13v2/chm13v2.0.fa
[ -s grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna ] || pigz -dc grch38_noalt/GRCh38_no_alt_analysis_set.fna.gz > grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
for f in hs37d5/hs37d5.fa chm13v2/chm13v2.0.fa grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna; do samtools faidx "$f"; done

# --- BWA indexes (GRCh38 index is pre-built by NCBI; the other two are built here, ~1 h each, in parallel)
if [ ! -s grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.sa ]; then (cd grch38_noalt && tar -xzf bwa_index.tar.gz); fi
mkdir -p ../logs
pids=()
if [ ! -s hs37d5/hs37d5.fa.sa ]; then
  bwa index hs37d5/hs37d5.fa > ../logs/bwa_index_hs37d5.log 2>&1 &
  pids+=("$!")
fi
if [ ! -s chm13v2/chm13v2.0.fa.sa ]; then
  bwa index chm13v2/chm13v2.0.fa > ../logs/bwa_index_chm13v2.log 2>&1 &
  pids+=("$!")
fi
for pid in "${pids[@]}"; do wait "$pid"; done
ls -la hs37d5 chm13v2 grch38_noalt
