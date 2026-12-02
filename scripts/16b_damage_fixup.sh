#!/usr/bin/env bash
# Re-run DamageProfiler (where the first pass failed) and mapDamage2 Bayesian damage estimation (needs R libs that were
# missing in the first pass) on the deduplicated BAMs from 16_adna_qc.sh. Usage: 16b_damage_fixup.sh <sample> <qc_dir>
set -euo pipefail
S=$1; O=$2/$S
cd "$(dirname "$0")/.."
REF=refs/cn1/CN1v1.0.1_maskedY_rCRS.fa
[ -s "$O/$S.qc_done.tsv" ] || { echo "not finished: $S"; exit 0; }
N=$(samtools view -c "$O/$S.dedup.bam")
if ! ls "$O"/damageprofiler/5pCtoT_freq.txt "$O"/damageprofiler/*/5pCtoT_freq.txt >/dev/null 2>&1; then
  F5=$(python3 -c "print(min(0.999, 5e6/max(1,$N)))")
  samtools view -b --subsample "$F5" --subsample-seed 3 -o "$O/$S.dp_sub.bam" "$O/$S.dedup.bam"
  rm -rf "$O/damageprofiler"
  damageprofiler -Xmx16g -i "$O/$S.dp_sub.bam" -r "$REF" -o "$O/damageprofiler" -title "$S" > "$O/damageprofiler.log" 2>&1 || true
  rm -f "$O/$S.dp_sub.bam"
fi
if [ ! -s "$O/mapdamage/Stats_out_MCMC_iter_summ_stat.csv" ]; then
  F1=$(python3 -c "print(min(0.999, 1e6/max(1,$N)))")
  samtools view -b --subsample "$F1" --subsample-seed 3 -o "$O/$S.md_sub.bam" "$O/$S.dedup.bam"
  rm -rf "$O/mapdamage"
  mapDamage -i "$O/$S.md_sub.bam" -r "$REF" -d "$O/mapdamage" --merge-reference-sequences > "$O/mapdamage.log" 2>&1 || true
  rm -f "$O/$S.md_sub.bam"
fi
echo "$S fixup done: $(ls $O/damageprofiler/5pCtoT_freq.txt $O/damageprofiler/*/5pCtoT_freq.txt 2>/dev/null | wc -l) dp, $(ls $O/mapdamage/Stats_out_MCMC_iter_summ_stat.csv 2>/dev/null | wc -l) md"
