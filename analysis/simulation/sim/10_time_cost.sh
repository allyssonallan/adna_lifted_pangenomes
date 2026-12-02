#!/usr/bin/env bash
# S3 (levioSAM2 Methods 4.6 analogue): wall time, CPU time (user+system) and peak RSS (GNU time -v) of direct
# mapping to each reference and of the lift step, on one fixed read set, with a fixed thread count.
# Usage: 10_time_cost.sh <sample> <fastq.gz> <outdir> <threads>
set -uo pipefail
S=$1; FQ=$2; OUT=$3; T=$4
HERE=$(cd "$(dirname "$0")" && pwd)
R=${LEVIOSAM2_ADNA_ROOT:?set LEVIOSAM2_ADNA_ROOT (see config/config.env)}
declare -A REF=( [hs37d5]=$R/refs/hs37d5/hs37d5.fa [grch38]=$R/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
                 [chm13]=$R/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa [cn1]=$R/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa )
declare -A CH=( [chm13_hs37d5]=$R/chains_full/chm13v2-hs37d5 [chm13_grch38]=$R/chains_full/chm13v2-grch38
                [cn1_hs37d5]=$R/chains_full/cn1-hs37d5.selfbuilt [cn1_grch38]=$R/chains_full/cn1-grch38.selfbuilt )
mkdir -p "$OUT"; TV="/usr/bin/time -v"
tm(){ # label, command...
  local lab=$1; shift
  "$HERE/memgate.sh" "s3_$lab" > /dev/null
  $TV -o "$OUT/$lab.time" bash -o pipefail -c "$*" > "$OUT/$lab.log" 2>&1 || echo "FAILED $lab"
}
RG="@RG\\tID:${S}\\tSM:${S}\\tLB:${S}\\tPL:ILLUMINA"
for r in hs37d5 grch38 chm13 cn1; do
  P=$OUT/$S.$r
  tm map_${r}__bwa_aln "bwa aln -t $T -l 32 -n 0.01 -o 2 ${REF[$r]} $FQ > $P.sai"
  tm map_${r}__samse_sort "bwa samse -r '$RG' ${REF[$r]} $P.sai $FQ | samtools sort -@ 2 -m 1500M -o $P.bam - && samtools index $P.bam"
  rm -f $P.sai
done
for s in chm13 cn1; do for t in hs37d5 grch38; do c=${CH[${s}_$t]}
  # project default: deferred reads taken from the direct target BAM
  tm lift_${s}_to_${t}__wrapper_deferred_from_direct "SRC=$s SEED=32 $HERE/04_leviosam2_adna.sh $S $OUT/$S.$s.bam $c.clft ${REF[$t]} $t $c.commit_source.bed $c.defer_target.bed $OUT 25 5 $T"
  # stand-alone lift (no direct BAM available): deferred reads re-aligned with bwa aln to the target
  mkdir -p $OUT/realign_${s}_$t
  tm lift_${s}_to_${t}__wrapper_realign_deferred "SRC=$s SEED=32 REALIGN=1 $HERE/04_leviosam2_adna.sh $S $OUT/$S.$s.bam $c.clft ${REF[$t]} $t $c.commit_source.bed $c.defer_target.bed $OUT/realign_${s}_$t 25 5 $T"
  # the leviosam2 lift command alone
  tm lift_${s}_to_${t}__leviosam2_lift_only "leviosam2 lift -C $c.clft -a $OUT/$S.$s.bam -p $OUT/liftonly_${s}_$t -O bam -t $T -m -f ${REF[$t]} -G 0 -S mapq:25 -S hdist:5 -r $c.commit_source.bed -D $c.defer_target.bed"
  rm -f $OUT/liftonly_${s}_$t-*.bam
done; done
{ echo -e "step\twall_s\tuser_s\tsys_s\tcpu_s\tmax_rss_gib\texit_status"
for f in $OUT/*.time; do lab=$(basename $f .time)
  awk -v lab=$lab -F': ' '/Elapsed/{n=split($2,a,":"); w=(n==3)?a[1]*3600+a[2]*60+a[3]:a[1]*60+a[2]} /User time/{u=$2} /System time/{s=$2} /Maximum resident/{m=$2/1048576} /Exit status/{e=$2}
     END{printf "%s\t%.1f\t%.1f\t%.1f\t%.1f\t%.2f\t%s\n", lab, w, u, s, u+s, m, e}' $f; done; } > $OUT/timings.tsv
cat $OUT/timings.tsv
