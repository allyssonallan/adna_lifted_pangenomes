#!/usr/bin/env bash
# VARIANT of the project wrapper used only as a sensitivity arm in S1: adds the levioSAM2 split rule `-S lifted`, so that reads
# that are confidently mapped to the source but cannot be lifted are DEFERRED (taken from the direct target BAM) instead of
# being committed as unmapped. Output prefix gets the suffix .Slifted. Everything else is identical to 04_leviosam2_adna.sh.
# levioSAM2 T2T -> GRC lift-over adapted to ancient DNA (single-end / collapsed reads mapped with bwa aln).
#
# Mirrors the single-end path of leviosam2/workflow/leviosam2.py (lift -> sort committed -> deferred -> re-align ->
# merge), with aDNA-specific changes:
#   1. Deferred reads are re-aligned with `bwa aln -l $SEED -n 0.01 -o 2` + samse (the upstream workflow only supports
#      bwa mem / bowtie2 / minimap2, unsuitable for 30-60 bp damaged fragments).
#      If the direct alignment of the SAME reads to the SAME target with the SAME parameters already exists
#      ($OUT/<sample>.<target>.bam, produced by run_full.py), deferred reads take their records from it
#      (samtools view -N) instead of being re-aligned: bwa aln is per-read deterministic, so this is equivalent
#      (only random tie-breaking among equally good hits - MAPQ 0 reads - can differ) and avoids re-aligning the
#      large unmapped fraction of low-endogenous libraries. Set REALIGN=1 to force re-alignment.
#   2. No `aln_score` commit rule: bwa aln/samse writes no AS:i tag, and the paper's BWA-MEM preset (AS >= 100)
#      assumes ~150 bp reads - every 30-60 bp aDNA read would fail it and be deferred.
#      Commit rules used: MAPQ (pre-lift) and edit distance NM (post-lift, recomputed with -m -f).
#   3. Default MAPQ commit threshold 25 (the MAPQ cut used in nf-core/eager human pop-gen runs), configurable.
# The BED files are those of levioSAM2-experiments: source-unliftable regions are always committed, low-mappability
# target regions are always deferred.
#
# Usage: [SRC=chm13|cn1] [SEED=1024] [REALIGN=0|1] 04_leviosam2_adna.sh <sample> <src.bam> <clft> <target.fa> <target_label>
#        <commit_source.bed> <defer_target.bed> <outdir> [mapq] [hdist] [threads]
set -euo pipefail
S=$1; IN=$2; CLFT=$3; TREF=$4; TLAB=$5; RBED=$6; DBED=$7; OUT=$8; MQ=${9:-25}; HD=${10:-5}; T=${11:-8}
mkdir -p "$OUT"
P="$OUT/${S}.${SRC:-chm13}_to_${TLAB}.Slifted"
DIRECT="$OUT/${S}.${TLAB}.bam"
leviosam2 lift -C "$CLFT" -a "$IN" -p "$P" -O bam -t "$T" -m -f "$TREF" -G 0 \
  -S lifted -S mapq:"$MQ" -S hdist:"$HD" -r "$RBED" -D "$DBED" > "$P.lift.log" 2>&1
samtools sort -@ "$T" -o "$P-committed-sorted.bam" "$P-committed.bam"
if [ "${REALIGN:-0}" = "0" ] && [ -s "$DIRECT" ]; then
  samtools view -@ 4 "$P-deferred.bam" | cut -f1 > "$P-deferred.names"
  samtools view -@ "$T" -b -F 0x900 -N "$P-deferred.names" -o "$P-deferred-realigned.unsorted.bam" "$DIRECT"
  samtools sort -@ "$T" -o "$P-deferred-realigned.bam" "$P-deferred-realigned.unsorted.bam"
  rm -f "$P-deferred-realigned.unsorted.bam" "$P-deferred.names"
  echo "deferred_source\tdirect_bam:$DIRECT" > "$P.deferred_source.tsv"
else
  samtools fastq "$P-deferred.bam" 2> /dev/null | bgzip -@ 2 > "$P-deferred.fq.gz"
  bwa aln -t "$T" -l "${SEED:-1024}" -n 0.01 -o 2 "$TREF" "$P-deferred.fq.gz" > "$P-deferred.sai" 2> "$P-deferred.aln.log"
  bwa samse -r "@RG\tID:${S}\tSM:${S}\tLB:${S}\tPL:ILLUMINA" "$TREF" "$P-deferred.sai" "$P-deferred.fq.gz" 2> /dev/null \
    | samtools sort -@ 2 -o "$P-deferred-realigned.bam" -
  rm -f "$P-deferred.sai"
  echo "deferred_source\tbwa_aln_realign" > "$P.deferred_source.tsv"
fi
samtools merge -f -@ "$T" -o "$P-final.bam" "$P-committed-sorted.bam" "$P-deferred-realigned.bam"
samtools index "$P-final.bam"
samtools flagstat "$P-final.bam" > "$P-final.flagstat"
echo -e "committed\t$(samtools view -c "$P-committed.bam")\ndeferred\t$(samtools view -c "$P-deferred.bam")" > "$P.split_counts.tsv"
rm -f "$P-committed.bam"
