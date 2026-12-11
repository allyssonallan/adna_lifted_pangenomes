#!/usr/bin/env bash
# Standard ancient-DNA authentication / QC on the full-run BAMs (one library per call).
#   input : full/bams/<S>/<S>.cn1.bam   (CN1 v1.0.1 maskedY + rCRS; closest reference for these individuals)
#           full/bams/<S>/<S>.hs37d5.bam (for ANGSD chrX contamination: HapMap resources are in b37 coordinates)
#   1. MAPQ>=25 primary reads; duplicates: DeDup -m for collapsed PE libraries (Brazil*), samtools markdup -r for SE
#      (position-based, the nf-core/eager choice for single-end / non-collapsed data)
#   2. preseq lc_extrap on the pre-dedup BAM (library complexity)
#   3. DamageProfiler (full misincorporation curves + fragment-length distribution) on <=5 M deduplicated reads
#   4. mapDamage2 (Bayesian damage model, <=1 M reads) -> damage parameters; --rescale only for non-UDG libraries
#   5. Endogenous / mtDNA summary: reads on chrM vs nuclear, mean mt depth
# Usage: 16_adna_qc.sh <sample> <outdir> [threads]
set -euo pipefail
S=$1; O=$2/$S; T=${3:-8}
cd "$(dirname "$0")/.."
REF=refs/cn1/CN1v1.0.1_maskedY_rCRS.fa
B=full/bams/$S/$S.cn1.bam
mkdir -p "$O"
samtools view -@ "$T" -b -F 0x904 -q 25 -o "$O/$S.q25.bam" "$B"
samtools index "$O/$S.q25.bam"
# library complexity (needs coordinate-sorted, duplicates present)
preseq lc_extrap -B -s 1000000 -e 1000000000 -o "$O/$S.preseq_lc_extrap.txt" "$O/$S.q25.bam" > "$O/preseq.log" 2>&1 || \
  echo "preseq failed (often: too few duplicates to extrapolate)" >> "$O/preseq.log"
if [[ "$S" == Brazil* ]]; then
  dedup -i "$O/$S.q25.bam" -m -o "$O" > "$O/dedup.log" 2>&1
  samtools sort -@ "$T" -o "$O/$S.dedup.bam" "$O/$S.q25_rmdup.bam" && rm -f "$O/$S.q25_rmdup.bam"
else
  samtools markdup -@ "$T" -r -s "$O/$S.q25.bam" "$O/$S.dedup.bam" 2> "$O/markdup.txt"
fi
samtools index "$O/$S.dedup.bam"
samtools idxstats "$O/$S.dedup.bam" > "$O/$S.idxstats.tsv"
samtools flagstat "$O/$S.dedup.bam" > "$O/$S.dedup.flagstat"
# damage + length: subsample to <= 5 M reads for DamageProfiler, <= 1 M for mapDamage2
N=$(samtools view -c "$O/$S.dedup.bam")
F5=$(python3 -c "print(min(0.999, 5e6/max(1,$N)))"); F1=$(python3 -c "print(min(0.999, 1e6/max(1,$N)))")
samtools view -@ "$T" -b --subsample "$F5" --subsample-seed 3 -o "$O/$S.dp_sub.bam" "$O/$S.dedup.bam"
damageprofiler -Xmx16g -i "$O/$S.dp_sub.bam" -r "$REF" -o "$O/damageprofiler" -title "$S" > "$O/damageprofiler.log" 2>&1 || echo "$S: DamageProfiler failed; retry in fixup" >&2
samtools view -@ "$T" -b --subsample "$F1" --subsample-seed 3 -o "$O/$S.md_sub.bam" "$O/$S.dedup.bam"
mapDamage -i "$O/$S.md_sub.bam" -r "$REF" -d "$O/mapdamage" --merge-reference-sequences --no-stats > "$O/mapdamage.log" 2>&1 || echo "$S: mapDamage failed; retry in fixup" >&2
mapDamage -i "$O/$S.md_sub.bam" -r "$REF" -d "$O/mapdamage" --merge-reference-sequences --stats-only >> "$O/mapdamage.log" 2>&1 || echo "$S: mapDamage stats failed; retry in fixup" >&2
rm -f "$O/$S.dp_sub.bam" "$O/$S.md_sub.bam" "$O/$S.q25.bam" "$O/$S.q25.bam.bai"
# This marker certifies deduplication, not completion of damage QC.
echo -e "$S\tdedup_reads\t$N" > "$O/$S.qc_done.tsv.tmp"
mv "$O/$S.qc_done.tsv.tmp" "$O/$S.qc_done.tsv"
