#!/usr/bin/env bash
# Verify, decompress and index the four references used by the full run (scripts/run_full.py REFS), exactly the
# files listed in config/references.tsv:
#   hs37d5          : GRCh37 + rCRS MT + EBV + hs37d5 decoy (1000 Genomes phase 2). What the cohort studies used
#                     (Maya 2025: hs37d5; Moreno-Mayar 2018 Science: build 37; Lindo 2016: hg19) and the nf-core/eager
#                     human pop-gen tutorial default. lh3 (2017) recommends hs37-1kg or hs37d5 for GRCh37.
#   GRCh38 no-alt   : NCBI analysis set (no ALT contigs, chrY PARs + duplicated centromeric arrays hard-masked, rCRS, EBV).
#                     Heng Li's recommended GRCh38 build. BWA index pre-built by NCBI.
#   CHM13v2.0       : T2T-CHM13v2.0 analysis set, chrY PARs hard-masked, rCRS (chm13v2.0_maskedY_rCRS). Source genome
#                     of the leviosam2 chains.
#   CN1 v1.0.1      : built in-house (scripts/06_prepare_cn1.sh header) or taken from the Zenodo deposit; it has no
#                     upstream download, so it must already be at refs/cn1/CN1v1.0.1_maskedY_rCRS.fa.
# Downloads go to the paths of config/references.tsv. Every file listed there is checked against its md5 (the .gz
# before decompressing, the FASTA after), so a truncated download or decompression is caught here.
# Outputs are written to a temporary name and renamed when complete, so an interrupted run is redone, not skipped.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p logs
TSV=config/references.tsv

md5_of() { awk -F'\t' -v f="$1" '$2 == f {print $4}' "$TSV"; }
check_md5() {  # check_md5 <path as in references.tsv>
  local exp obs; exp=$(md5_of "$1")
  [ -n "$exp" ] || { echo "no md5 for $1 in $TSV" >&2; return 1; }
  obs=$(md5sum "$1" | awk '{print $1}')
  echo "$1 expected=$exp observed=$obs"
  [ "$exp" = "$obs" ] || { echo "md5 mismatch: $1" >&2; return 1; }
}
need() { [ -s "$1" ] || { echo "missing $1: $2" >&2; exit 1; }; }
decompress() {  # decompress <gz> <fa>: verify the .gz, decompress via a temporary file, verify the FASTA
  local gz=$1 fa=$2
  if [ ! -s "$fa" ]; then
    need "$gz" "download it (see $TSV, column source_as_recorded)"
    check_md5 "$gz"
    pigz -dc "$gz" > "$fa.tmp" && mv "$fa.tmp" "$fa"
  fi
  check_md5 "$fa"
}

HS37=refs/hs37d5/hs37d5.fa
GRCH38=refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
CHM13=refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa
CN1=refs/cn1/CN1v1.0.1_maskedY_rCRS.fa

# --- verify + decompress (hs37d5.fa.gz carries a razip trailer, so md5 is used instead of `gzip -t`)
decompress refs/hs37d5/hs37d5.fa.gz "$HS37"
decompress refs/grch38_noalt/GRCh38_no_alt_analysis_set.fna.gz "$GRCH38"
decompress refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa.gz "$CHM13"
need "$CN1" "build it with the steps in scripts/06_prepare_cn1.sh or copy it from the Zenodo deposit (docs/ZENODO.md)"
check_md5 "$CN1"

# --- faidx
for f in "$HS37" "$GRCH38" "$CHM13" "$CN1"; do [ -s "$f.fai" ] || samtools faidx "$f"; done

# --- BWA indexes. GRCh38: NCBI pre-built index (md5 from NCBI's md5checksums.txt). The other three are built here
#     (~1 h each) in parallel; each job's exit status is checked, and the .sa (written last by bwa) is only trusted
#     once the job has finished.
if [ ! -s "$GRCH38.sa" ]; then
  (cd refs/grch38_noalt
   exp=$(grep -E 'no_alt_analysis_set.fna.bwa_index.tar.gz$' md5checksums.txt | awk '{print $1}')
   obs=$(md5sum bwa_index.tar.gz | awk '{print $1}')
   echo "bwa_index.tar.gz expected=$exp observed=$obs"
   [ -n "$exp" ] && [ "$exp" = "$obs" ] || { echo "md5 mismatch: bwa_index.tar.gz" >&2; exit 1; }
   tar -xzf bwa_index.tar.gz)
fi
pids=()
for f in "$HS37" "$CHM13" "$CN1"; do
  if [ ! -s "$f.sa" ]; then
    log=logs/bwa_index_$(basename "$f").log
    (bwa index -p "$f.tmpidx" "$f" > "$log" 2>&1 &&
       for e in amb ann bwt pac sa; do mv "$f.tmpidx.$e" "$f.$e"; done) &
    pids+=($!)
  fi
done
for p in "${pids[@]}"; do wait "$p"; done
ls -la refs/hs37d5 refs/grch38_noalt refs/chm13v2_maskedY_rCRS refs/cn1
