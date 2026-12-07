#!/usr/bin/env bash
# Map CN1-origin simulated reads to CN1, hs37d5, GRCh38 (project settings: bwa aln -l 32 -n 0.01 -o 2 + samse; reads in
# 500k-read chunks so that samse runs in parallel) and lift with the project wrapper (unchanged copy of
# scripts/04_leviosam2_adna.sh; deferred reads from the direct target BAM). On disk under E/sim/bams; run under io_slot.
# Usage: E_sim_map.sh <sample> <fq.gz> <threads>     extra arms: CN1DEFER="label:target:chainprefix:bed ..."
set -euo pipefail
S=$1; FQ=$2; TH=$3
E=/home/test1/adna_clinical/revision_tracks/E; X=/home/test1/adna_clinical/leviosam2_experiments
export PATH=/home/test1/.claude-science/conda/envs/leviosam/bin:$PATH
declare -A REF=([cn1]=$X/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa [hs37d5]=$X/refs/hs37d5/hs37d5.fa [grch38]=$X/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna)
B=$E/sim/bams/$S; mkdir -p $B/chunks $E/sim/logs
if [ ! -e $B/chunks/.done ]; then rm -f $B/chunks/c*; zcat $FQ | split -l 2000000 -d -a 2 --filter='bgzip -@2 > $FILE.fq.gz' - $B/chunks/c; touch $B/chunks/.done; fi
NCH=$(ls $B/chunks/c*.fq.gz | wc -l); CT=$(( TH / NCH > 1 ? TH / NCH : 2 ))
for r in cn1 hs37d5 grch38; do
  [ -e $B/$S.$r.done ] && continue
  ls $B/chunks/c*.fq.gz | xargs -P $NCH -I{} bash -c "set -o pipefail; c=\$(basename {} .fq.gz); bwa aln -t $CT -l 32 -n 0.01 -o 2 ${REF[$r]} {} > $B/\$c.$r.sai 2> $B/\$c.$r.aln.log && bwa samse -r '@RG\tID:$S\tSM:$S\tLB:$S\tPL:ILLUMINA' ${REF[$r]} $B/\$c.$r.sai {} 2>> $B/\$c.$r.aln.log | samtools sort -@ 2 -m 1G -o $B/\$c.$r.bam - && rm -f $B/\$c.$r.sai"
  samtools merge -f -@ 16 -o $B/$S.$r.bam $B/c[0-9][0-9].$r.bam && samtools index $B/$S.$r.bam && samtools quickcheck $B/$S.$r.bam
  samtools flagstat -@ 8 $B/$S.$r.bam > $B/$S.$r.flagstat; rm -f $B/c[0-9][0-9].$r.bam; touch $B/$S.$r.done
done
C=$X/chains_full
lift() { # <srclabel> <target> <chainprefix> <defer_bed>
  [ -e $B/$S.$1_to_$2.done ] && return 0
  [ "$1" = cn1 ] || ln -sf $S.cn1.bam $B/$S.$1.bam
  SRC=$1 SEED=32 $E/scripts/04_leviosam2_adna.sh $S $B/$S.cn1.bam $3.clft ${REF[$2]} $2 $3.commit_source.bed $4 $B 25 5 $TH
  samtools quickcheck $B/$S.$1_to_$2-final.bam && touch $B/$S.$1_to_$2.done
}
lift cn1 hs37d5 $C/cn1-hs37d5.selfbuilt $C/cn1-hs37d5.selfbuilt.defer_target.bed
lift cn1 grch38 $C/cn1-grch38.selfbuilt $C/cn1-grch38.selfbuilt.defer_target.bed
lift cn1off grch38 $C/cn1-grch38.official $C/cn1-grch38.official.defer_target.bed
for d in ${CN1DEFER:-}; do IFS=: read lab tg cp bed <<< "$d"; lift $lab $tg $cp $bed; done
echo MAP_DONE $S
